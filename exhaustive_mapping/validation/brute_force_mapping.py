#!/usr/bin/env python3
"""Independent exhaustive Hamming-distance oracle for small linear references."""
import argparse
import csv
from pathlib import Path

BASES = frozenset('ACGT')
REFERENCE_BASES = BASES | {'N'}
COMPLEMENT = str.maketrans('ACGT', 'TGCA')
HIT_FIELDS = ('read_id', 'chr', 'start', 'end', 'strand', 'mismatches')


def reverse_complement(seq):
    return seq.translate(COMPLEMENT)[::-1]


def fasta_records(path):
    name = None
    pieces = []
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if name is not None:
                    yield name, ''.join(pieces).upper()
                fields = line[1:].split()
                if not fields:
                    raise ValueError('Empty FASTA ID')
                name, pieces = fields[0], []
            else:
                if name is None:
                    raise ValueError('Sequence before FASTA header')
                pieces.append(line)
        if name is not None:
            yield name, ''.join(pieces).upper()


def fastq_records(path):
    with open(path) as handle:
        while True:
            header = handle.readline()
            if not header:
                break
            seq = handle.readline().rstrip('\r\n').upper()
            plus = handle.readline()
            quality = handle.readline().rstrip('\r\n')
            fields = header[1:].split()
            if not header.startswith('@') or not fields or not plus.startswith('+') or not seq or len(seq) != len(quality):
                raise ValueError(f'Malformed FASTQ record: {header.rstrip()}')
            yield fields[0], seq


def unique_records(records, label):
    result = {}
    for name, seq in records:
        if name in result or not seq:
            raise ValueError(f'Duplicate ID or empty sequence in {label}: {name}')
        result[name] = seq
    if not result:
        raise ValueError(f'No records in {label}')
    return result


def all_hits(read, reference, k):
    """Yield (contig, start, end, strand, distance); zero-based half-open; N on either side counts as a mismatch, including N-N."""
    if not read or not set(read) <= REFERENCE_BASES or not 0 <= k <= len(read):
        raise ValueError('Expected an ACGTN read and 0 <= k <= read length')
    if read.count('N') > k:
        return
    size = len(read)
    orientations = (('+', read), ('-', reverse_complement(read)))
    for chrom, seq in reference.items():
        for start in range(len(seq) - size + 1):
            window = seq[start:start + size]
            if not set(window) <= REFERENCE_BASES:
                continue
            for strand, query in orientations:
                distance = sum(a != b or a == 'N' for a, b in zip(query, window))
                if distance <= k:
                    yield chrom, start, start + size, strand, distance


def status(n):
    return 'Unmapped' if n == 0 else 'Unique' if n == 1 else 'Multi'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reference', required=True, type=Path)
    parser.add_argument('--reads', required=True, type=Path, help='Four-line FASTQ')
    parser.add_argument('--max-mismatches', type=int, default=2)
    parser.add_argument('--out-dir', required=True, type=Path)
    args = parser.parse_args()
    ref = unique_records(fasta_records(args.reference), 'reference')
    reads = unique_records(fastq_records(args.reads), 'reads')
    if any(not set(s) <= REFERENCE_BASES for s in ref.values()):
        parser.error('Reference must contain only ACGTN')
    if any(not set(s) <= REFERENCE_BASES or not 0 <= args.max_mismatches <= len(s) for s in reads.values()):
        parser.error('Reads must contain only ACGTN; mismatch threshold must be between 0 and read length')
    args.out_dir.mkdir(parents=True, exist_ok=True)
    with (args.out_dir / 'hits.tsv').open('x', newline='') as hf, (args.out_dir / 'status.tsv').open('x', newline='') as sf:
        hits = csv.writer(hf, delimiter='\t', lineterminator='\n')
        stats = csv.writer(sf, delimiter='\t', lineterminator='\n')
        hits.writerow(HIT_FIELDS)
        stats.writerow(('read_id', 'length', 'k', 'n_hits', 'n_best_hits', 'min_mismatches', 'all_hits_status', 'best_hit_status'))
        for rid, read in reads.items():
            counts = [0] * (args.max_mismatches + 1)
            for hit in all_hits(read, ref, args.max_mismatches):
                hits.writerow((rid, *hit))
                counts[hit[-1]] += 1
            total = 0
            minimum = next((i for i, n in enumerate(counts) if n), None)
            for k, n in enumerate(counts):
                total += n
                best = counts[minimum] if minimum is not None and minimum <= k else 0
                stats.writerow((rid, len(read), k, total, best, minimum if best else '', status(total), status(best)))
    print(f'Processed {len(reads)} reads against {len(ref)} contigs')


if __name__ == '__main__':
    main()
