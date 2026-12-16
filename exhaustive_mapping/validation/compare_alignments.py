#!/usr/bin/env python3
"""Compare single-end SAM alignments against an independent Hamming oracle."""
import argparse
import csv
import re
from collections import Counter
from pathlib import Path

from brute_force_mapping import (
    BASES, REFERENCE_BASES, HIT_FIELDS, fasta_records, fastq_records, reverse_complement,
    status, unique_records,
)


def tsv_rows(path):
    with open(path, newline='') as f:
        yield from csv.DictReader(f, delimiter='\t')


def write_tsv(path, fields, rows):
    with open(path, 'x', newline='') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(fields)
        w.writerows(rows)


def oracle_hits(oracle_dir, reads, k):
    """Check that the oracle contains all input IDs and the requested threshold."""
    counts = {}
    for row in tsv_rows(oracle_dir / 'status.tsv'):
        if int(row['k']) != k:
            continue
        rid = row['read_id']
        if rid in counts or rid not in reads or int(row['length']) != len(reads[rid]):
            raise ValueError(f'Oracle status ID/length mismatch: {rid}')
        counts[rid] = int(row['n_hits'])
    if set(counts) != set(reads):
        raise ValueError('Oracle status does not cover all input IDs at requested k')
    hits = set()
    for row in tsv_rows(oracle_dir / 'hits.tsv'):
        rid = row['read_id']
        mm = int(row['mismatches'])
        if rid not in reads or mm < 0:
            raise ValueError(f'Invalid oracle hit: {row}')
        if mm > k:
            continue
        hit = (rid, row['chr'], int(row['start']), int(row['end']), row['strand'], mm)
        if hit in hits:
            raise ValueError(f'Duplicate oracle hit: {hit}')
        hits.add(hit)
    observed = Counter(h[0] for h in hits)
    if any(observed[rid] != n for rid, n in counts.items()):
        raise ValueError('Oracle hits and status counts disagree')
    return hits


def normalize_record(fields, reads, reference, k):
    """Return a hit or None (unmapped). Use original FASTQ, not SAM NM as truth."""
    if len(fields) < 11:
        raise ValueError('SAM record has fewer than 11 fields')
    rid, flag_s, chrom, pos_s, _, cigar = fields[:6]
    flag = int(flag_s)
    if rid not in reads:
        raise ValueError('Unknown read ID')
    if not 0 <= flag <= 65535 or flag & 0x1:
        raise ValueError('Invalid flag or paired-end record')
    if flag & 0x4:
        return None
    if flag & 0x800:
        raise ValueError('Supplementary alignment')
    if chrom not in reference:
        raise ValueError('Unknown reference contig')
    seq = reads[rid]
    strand = '-' if flag & 0x10 else '+'
    query = reverse_complement(seq) if strand == '-' else seq
    start = int(pos_s) - 1
    end = start + len(query)
    if start < 0 or end > len(reference[chrom]):
        raise ValueError('Alignment outside contig')
    ops = re.findall(r'([1-9][0-9]*)([M=X])', cigar)
    if not ops or ''.join(n + op for n, op in ops) != cigar or sum(int(n) for n, _ in ops) != len(query):
        raise ValueError('CIGAR is not a full-length ungapped alignment')
    window = reference[chrom][start:end]
    if not set(window) <= REFERENCE_BASES:
        raise ValueError('Reference window contains unsupported bases')
    if fields[9] != '*' and fields[9].upper() != query:
        raise ValueError('SAM SEQ differs from oriented input read')
    mismatch = [a != b or a == 'N' for a, b in zip(query, window)]
    offset = 0
    for n, op in ops:
        n = int(n)
        part = mismatch[offset:offset+n]
        if (op == '=' and any(part)) or (op == 'X' and not all(part)):
            raise ValueError('Explicit CIGAR match/mismatch disagrees with sequence')
        offset += n
    mm = sum(mismatch)
    nm = [tag for tag in fields[11:] if tag.startswith('NM:')]
    if nm and (len(nm) != 1 or not re.fullmatch(r'NM:i:[0-9]+', nm[0]) or int(nm[0][5:]) != mm):
        raise ValueError('NM disagrees with independently computed Hamming distance')
    if mm > k:
        raise ValueError(f'Hamming distance {mm} exceeds threshold {k}')
    return rid, chrom, start, end, strand, mm


def normalize_sam(path, reads, reference, k, duplicate_counts=None):
    hits, invalid = set(), []
    duplicates, unmapped_records, mapped_records = 0, 0, 0
    with open(path) as f:
        for line_number, line in enumerate(f, 1):
            if line.startswith('@'):
                continue
            fields = line.rstrip('\r\n').split('\t')
            try:
                hit = normalize_record(fields, reads, reference, k)
            except ValueError as exc:
                invalid.append((line_number, fields[0], str(exc), line.rstrip('\r\n').replace('\t', ' | ')))
                continue
            if hit is None:
                unmapped_records += 1
                continue
            mapped_records += 1
            if hit in hits:
                duplicates += 1
                if duplicate_counts is not None:
                    duplicate_counts[hit] += 1
            hits.add(hit)
    return hits, invalid, duplicates, unmapped_records, mapped_records


def normalize_razers(path, reads, reference, k, duplicate_counts=None):
    """Native single-end .razers output, position-format 0, named contigs/reads."""
    hits, invalid = set(), []
    duplicates, mapped_records = 0, 0
    with open(path) as f:
        for line_number, line in enumerate(f, 1):
            fields = line.rstrip('\r\n').split('\t')
            try:
                if len(fields) != 8:
                    raise ValueError('Expected eight native RazerS fields')
                rid, read_start, read_end, direction, chrom, start_s, end_s, identity = fields
                if rid not in reads or chrom not in reference or direction not in ('F', 'R'):
                    raise ValueError('Unknown read/contig or invalid orientation')
                seq = reads[rid]
                start, end = int(start_s), int(end_s)
                if int(read_start) != 0 or int(read_end) != len(seq) or start < 0 or end > len(reference[chrom]) or end-start != len(seq):
                    raise ValueError('Not a full-length ungapped interval')
                strand = '+' if direction == 'F' else '-'
                query = seq if strand == '+' else reverse_complement(seq)
                window = reference[chrom][start:end]
                mm = sum(a != b or a == 'N' for a,b in zip(query, window))
                if mm > k:
                    raise ValueError('Recomputed mismatch count exceeds threshold')
                # SeqAn outputFormat.h prints identity with %.5g (rounded).
                if not abs(float(identity) - 100.0*(1-mm/len(seq))) <= 0.001:
                    raise ValueError('Identity disagrees with recomputed mismatch count')
                hit = (rid, chrom, start, end, strand, mm)
            except ValueError as exc:
                invalid.append((line_number, fields[0], str(exc), line.rstrip('\r\n').replace('\t', ' | ')))
                continue
            mapped_records += 1
            if hit in hits:
                duplicates += 1
                if duplicate_counts is not None:
                    duplicate_counts[hit] += 1
            hits.add(hit)
    return hits, invalid, duplicates, 0, mapped_records


def compare(reference_path, reads_path, oracle_dir, sam_path, k, out_dir):
    reference = unique_records(fasta_records(reference_path), 'reference')
    reads = unique_records(fastq_records(reads_path), 'reads')
    if any(not set(s) <= REFERENCE_BASES for s in reference.values()):
        raise ValueError('Reference must contain only ACGTN')
    lengths = {len(s) for s in reads.values()}
    if len(lengths) != 1 or any(not set(s) <= REFERENCE_BASES for s in reads.values()):
        raise ValueError('Expected ACGTN reads of one length per validation run')
    length = next(iter(lengths))
    if not 0 <= k <= length:
        raise ValueError('Invalid mismatch threshold')
    expected = oracle_hits(oracle_dir, reads, k)
    duplicate_counts = Counter()
    normalizer = normalize_razers if sam_path.suffix == '.razers' else normalize_sam
    actual, invalid, duplicates, unmapped, mapped = normalizer(sam_path, reads, reference, k, duplicate_counts)
    missing = expected - actual
    extra = actual - expected
    exp_n, obs_n = Counter(h[0] for h in expected), Counter(h[0] for h in actual)
    missing_n, extra_n = Counter(h[0] for h in missing), Counter(h[0] for h in extra)
    invalid_n = Counter(row[1] for row in invalid)
    exp_min, obs_min = {}, {}
    exp_best, obs_best = Counter(), Counter()
    for hits, minimum, best in ((expected, exp_min, exp_best), (actual, obs_min, obs_best)):
        for h in hits:
            rid, mm = h[0], h[-1]
            if rid not in minimum or mm < minimum[rid]:
                minimum[rid], best[rid] = mm, 1
            elif mm == minimum[rid]:
                best[rid] += 1
    discordant = sum(bool(missing_n[rid] or extra_n[rid] or invalid_n[rid]) for rid in reads)
    all_status_diff = sum(status(exp_n[r]) != status(obs_n[r]) for r in reads)
    best_status_diff = sum(status(exp_best[r]) != status(obs_best[r]) for r in reads)
    passed = not (missing or extra or invalid)
    out_dir.mkdir(parents=True, exist_ok=False)
    write_tsv(out_dir / 'normalized_hits.tsv', HIT_FIELDS, sorted(actual))
    write_tsv(out_dir / 'duplicate_hits.tsv', (*HIT_FIELDS, 'extra_copies'),
              ((*h, n) for h, n in sorted(duplicate_counts.items())))
    write_tsv(out_dir / 'missing_hits.tsv', HIT_FIELDS, sorted(missing))
    write_tsv(out_dir / 'extra_hits.tsv', HIT_FIELDS, sorted(extra))
    write_tsv(out_dir / 'invalid_records.tsv', ('sam_line', 'read_id', 'reason', 'record'), invalid)
    write_tsv(out_dir / 'per_read.tsv',
              ('read_id', 'expected_hits', 'observed_hits', 'missing_hits', 'extra_hits',
               'invalid_records', 'expected_min_mm', 'observed_min_mm',
               'expected_all_status', 'observed_all_status',
               'expected_best_status', 'observed_best_status'),
              ((r, exp_n[r], obs_n[r], missing_n[r], extra_n[r], invalid_n[r],
                exp_min.get(r, ''), obs_min.get(r, ''), status(exp_n[r]), status(obs_n[r]),
                status(exp_best[r]), status(obs_best[r])) for r in reads))
    fields = ('length', 'k', 'n_reads', 'expected_hits', 'observed_hits', 'matched_hits',
              'missing_hits', 'extra_hits', 'invalid_records', 'duplicate_hits',
              'mapped_records_valid', 'unmapped_records', 'discordant_reads',
              'all_hits_status_disagreements', 'best_hit_status_disagreements', 'status')
    summary = (length, k, len(reads), len(expected), len(actual), len(expected & actual),
               len(missing), len(extra), len(invalid), duplicates, mapped, unmapped,
               discordant, all_status_diff, best_status_diff, 'PASS' if passed else 'FAIL')
    write_tsv(out_dir / 'summary.tsv', fields, [summary])
    print('\t'.join(fields))
    print('\t'.join(map(str, summary)))
    return passed


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--reference', required=True, type=Path)
    p.add_argument('--reads', required=True, type=Path)
    p.add_argument('--oracle-dir', required=True, type=Path)
    input_group = p.add_mutually_exclusive_group(required=True)
    input_group.add_argument('--sam', type=Path)
    input_group.add_argument('--razers', type=Path, help='Native .razers file (position-format 0)')
    p.add_argument('--max-mismatches', required=True, type=int)
    p.add_argument('--out-dir', required=True, type=Path)
    a = p.parse_args()
    return 0 if compare(a.reference, a.reads, a.oracle_dir, a.sam or a.razers, a.max_mismatches, a.out_dir) else 1


if __name__ == '__main__':
    raise SystemExit(main())
