#!/usr/bin/env python3
"""Quick benchmark of existing filtered RC files against restored Hamming signatures."""
import argparse
import csv
import gzip
import json
import multiprocessing as mp
import re
from collections import Counter
from itertools import product
from pathlib import Path

ARMS = ('rna', 'dna')
MAPPERS = ('bwa', 'star', 'hisat2', 'bowtie2')
KEYS = tuple(product(('all_hits', 'best_hit'), range(4)))
PRIMARY = KEYS.index(('best_hit', 1))
RC = 'filtered_raw_contacts_Unique_RNA.tab.rc'
RAW = 'raw_contacts_Unique_RNA.tab.rc'
NAME = re.compile(r'(rna|dna)_(bwa|star|hisat2|bowtie2)_([0-9]+)\Z')
FULL = re.compile(r'(?:[1-9][0-9]*[M=X])+\Z')
OPS = re.compile(r'([1-9][0-9]*)([MIDNSHP=X])')
PILOT = {'rna_bwa_103', 'dna_bwa_50', 'rna_star_227', 'dna_star_10',
         'rna_hisat2_425', 'dna_hisat2_77', 'rna_bowtie2_327', 'dna_bowtie2_237'}
REF = {}
TOTALS = {}
N = 0


def chrom(s):
    return s[3:] if s.startswith('chr') else s


def read_tsv(path):
    with gzip.open(path, 'rt', newline='') as f:
        yield from csv.DictReader(f, delimiter='\t')


def load_reference(post):
    global REF, TOTALS, N
    summary = json.loads((post / 'summary.json').read_text())
    if summary['status'] != 'PASS' or summary['thresholds'] != list(range(4)):
        raise ValueError('Expected PASS restored Hamming reference with k=0..3')
    N = summary['n_pairs']
    seqs = {}
    for row in read_tsv(post / 'sequences.tsv.gz'):
        rid, arm = row['seq_id'], row['arm']
        mask = sum(1 << i for i, (kind, k) in enumerate(KEYS)
                   if row[f'{kind}_k{k}'] == 'Unique')
        locus = None
        if mask:
            locus = (chrom(row['best_chr']), int(row['best_start']),
                     int(row['best_end']), row['best_strand'])
            if locus[3] not in ('+', '-') or locus[2] - locus[1] != int(row['length']):
                raise ValueError(f'Bad oracle locus: {rid}')
        if rid in seqs or arm not in ARMS:
            raise ValueError(f'Bad/duplicate sequence ID: {rid}')
        seqs[rid] = (arm, int(row['length']), mask, locus)
    if len(seqs) != summary['n_distinct_sequences']:
        raise ValueError('Sequence count differs from summary')
    REF = {arm: {} for arm in ARMS}
    TOTALS = {arm: Counter() for arm in ARMS}
    seen_pairs = set()
    ref_pair = 0
    for index, row in enumerate(read_tsv(post / 'contacts.tsv.gz')):
        pid = row['pair_id']
        if pid in seen_pairs:
            raise ValueError(f'Duplicate pair: {pid}')
        seen_pairs.add(pid)
        both = True
        for arm in ARMS:
            rid = row[f'{arm}_read_id']
            seq_arm, length, mask, locus = seqs[row[f'{arm}_seq_id']]
            row_mask = sum(1 << i for i, (kind, k) in enumerate(KEYS)
                           if row[f'{arm}_{kind}_k{k}'] == 'Unique')
            if (rid in REF[arm] or seq_arm != arm or length != int(row[f'{arm}_length'])
                    or row_mask != mask):
                raise ValueError(f'Inconsistent restored ID/sequence: {rid}')
            REF[arm][rid] = (index, length, mask, locus)
            TOTALS[arm][mask] += 1
            both &= bool(mask & (1 << PRIMARY))
        ref_pair += both
    if any(len(REF[arm]) != N for arm in ARMS):
        raise ValueError('Pair/read count differs from summary')
    expected = {(x['arm'], x['definition'], x['k']): x['count']
                for x in summary['original_read_stats'] if x['status'] == 'Unique'}
    for arm in ARMS:
        for i, (kind, k) in enumerate(KEYS):
            if count_unique(TOTALS[arm], i) != expected[arm, kind, k]:
                raise ValueError('Reference unique count differs from summary')
    if ref_pair != summary['both_unique_contact_counts']['best_hit__best_hit'][1][1]:
        raise ValueError('Reference pair count differs from summary')
    print(f'Oracle loaded: {N} pairs, {len(seqs)} distinct sequences, {ref_pair} best-hit k=1 pairs', flush=True)
    return ref_pair


def count_unique(hist, index):
    return sum(n for mask, n in hist.items() if mask & (1 << index))


def metrics(tp, pred, truth):
    p = tp / pred if pred else 0.0
    r = tp / truth if truth else 0.0
    def f(beta):
        denom = beta*beta*truth + pred
        return (1+beta*beta)*tp/denom if denom else 0.0
    return dict(tp=tp, fp=pred-tp, fn=truth-tp, precision=p, recall=r,
                f025=f(.25), f05=f(.5), f1=f(1))


def mark(buf, i):
    buf[i >> 3] |= 1 << (i & 7)


def present(buf, i):
    return bool(buf[i >> 3] & (1 << (i & 7)))


def scan(job):
    name, arm, mapper, path, zero_raw = job
    refs = REF[arm]
    size = (N + 7) // 8
    selected, comparable, primary_tp = (bytearray(size) for _ in range(3))
    good_hist, match_hist, outside_hist = Counter(), Counter(), Counter()
    special = Counter()
    n = 0
    if zero_raw:
        # Zero-output configurations are included only when a raw header-only file exists.
        with open(path) as f:
            if not f.readline().startswith('read_id\t') or any(line.strip() for line in f):
                raise ValueError('Expected header-only raw contacts')
    else:
        with open(path) as f:
            header = f.readline().rstrip('\r\n').split('\t')
            wanted = ['read_id', 'pairtype', f'{arm}_chr', f'{arm}_start',
                      f'{arm}_end', f'{arm}_strand', f'{arm}_cigar']
            if any(header.count(x) != 1 for x in wanted):
                raise ValueError('Required RC fields missing/duplicated: ' + str(header))
            idx = tuple(header.index(x) for x in wanted)
            maxidx = max(idx)
            for line_no, line in enumerate(f, 2):
                if not line.strip():
                    continue
                fields = line.rstrip('\r\n').split('\t', maxidx + 1)
                if len(fields) <= maxidx:
                    raise ValueError(f'Truncated RC row {line_no}')
                rid, pairtype, ch, start, end, strand, cigar = (fields[i] for i in idx)
                if pairtype != 'U' or rid not in refs:
                    raise ValueError(f'Unexpected pairtype/ID at row {line_no}: {rid}, {pairtype}')
                i, length, mask, locus = refs[rid]
                if present(selected, i):
                    raise ValueError(f'Duplicate retained read: {rid}')
                mark(selected, i)
                n += 1
                if FULL.fullmatch(cigar):
                    aligned = int(cigar[:-1]) if cigar.endswith('M') and cigar[:-1].isdigit() else sum(int(v) for v, _ in OPS.findall(cigar))
                    if aligned != length:
                        special['partial_length'] += 1
                        outside_hist[mask] += 1
                        continue
                    pos, stop = int(start)-1, int(end)
                    if pos < 0 or stop-pos != length or strand not in ('+', '-') or ch == '*':
                        raise ValueError(f'Unexpected RC coordinates at row {line_no}: {rid}')
                    mark(comparable, i)
                    good_hist[mask] += 1
                    if locus is not None and (chrom(ch), pos, stop, strand) == locus:
                        match_hist[mask] += 1
                        if mask & (1 << PRIMARY):
                            mark(primary_tp, i)
                else:
                    ops = OPS.findall(cigar)
                    if not ops or ''.join(v+op for v, op in ops) != cigar:
                        raise ValueError(f'Unexpected CIGAR at row {line_no}: {cigar}')
                    kinds = {op for _, op in ops}
                    special['spliced'] += 'N' in kinds
                    special['indel'] += bool(kinds & {'I', 'D'})
                    special['clipped'] += bool(kinds & {'S', 'H'})
                    special['other_cigar'] += bool(kinds & {'P'})
                    outside_hist[mask] += 1
    comp = sum(good_hist.values())
    outside = sum(outside_hist.values())
    if n != comp + outside:
        raise ValueError('Retained count mismatch')
    rows = []
    for index, (kind, k) in enumerate(KEYS):
        truth = count_unique(TOTALS[arm], index)
        tp = count_unique(match_hist, index)
        wrong = count_unique(good_hist, index) - tp
        row = dict(config=name, arm=arm, mapper=mapper, definition=kind, k=k,
                   input_reads=N, ref_unique=truth, retained=n, comparable=comp,
                   outside_hamming=outside, outside_ref_unique=count_unique(outside_hist, index),
                   wrong_locus=wrong, ref_not_unique=comp-count_unique(good_hist,index),
                   spliced=special['spliced'], indel=special['indel'], clipped=special['clipped'],
                   partial_length=special['partial_length'], other_cigar=special['other_cigar'],
                   **metrics(tp, comp, truth),
                   confirmed_fraction_all=tp/n if n else 0.0,
                   f025_all_retained=metrics(tp, n, truth)['f025'])
        rows.append(row)
    return rows, (int.from_bytes(selected,'little'), int.from_bytes(comparable,'little'), int.from_bytes(primary_tp,'little'))


def safe_scan(job):
    try:
        return job, scan(job), None
    except Exception as exc:
        return job, None, f'{type(exc).__name__}: {exc}'


def inventory(work, pilot):
    jobs, missing = [], []
    names = set()
    for bam in sorted((work / 'mapping').glob('*/*/output_sorted.bam')):
        name = bam.parent.name
        m = NAME.fullmatch(name)
        if not m or bam.parent.parent.name != m[2]:
            continue
        if pilot and name not in PILOT:
            continue
        if name in names:
            raise ValueError(f'Duplicate BAM config: {name}')
        names.add(name)
        candidates = [work / d / name / RC for d in ('filtered_contacts','filtered_contacts_ziro')]
        existing = [p for p in candidates if p.is_file()]
        if len(existing) == 1:
            jobs.append((name, m[1], m[2], existing[0], False))
        elif not existing:
            raw = work / 'raw_contacts_ziro' / name / RAW
            if raw.is_file():
                jobs.append((name, m[1], m[2], raw, True))
            else:
                missing.append((name, 'Missing filtered RC'))
        else:
            missing.append((name, 'Ambiguous filtered RC (two files)'))
    if pilot:
        missing.extend((name,'Missing pilot BAM') for name in sorted(PILOT-names))
    if not jobs:
        raise ValueError('No matching BAM/RC configurations')
    return jobs, missing


def write_rows(path, rows):
    if rows:
        with path.open('w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
            w.writeheader(); w.writerows(rows)


def plots(out, rows):
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
    except ImportError:
        print('matplotlib not installed; TSV results are complete', flush=True)
        return
    for arm in ARMS:
        fig, ax = plt.subplots(figsize=(7,5))
        for mapper in MAPPERS:
            vals = [r for r in rows if r['arm']==arm and r['mapper']==mapper]
            if not vals:
                continue
            best = max(vals, key=rank)
            line = ax.scatter([r['recall'] for r in vals], [r['precision'] for r in vals], s=13, alpha=.55, label=mapper)
            ax.scatter(best['recall'], best['precision'], marker='*', s=135, color=line.get_facecolor()[0], edgecolor='black')
        ax.set(xlabel='Recall (full oracle denominator)', ylabel='Precision (Hamming-compatible RC)',
               xlim=(-.02,1.02), ylim=(-.02,1.02), title=f'{arm.upper()} | best-hit, k=1')
        ax.grid(alpha=.2); ax.legend(); fig.tight_layout()
        fig.savefig(out / f'precision_recall_{arm}.png', dpi=180); plt.close(fig)


def rank(row):
    return row['f025'], row['f025_all_retained'], row['tp'], row['config']


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--work', type=Path, required=True)
    p.add_argument('--post', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--workers', type=int, default=8)
    p.add_argument('--pilot', action='store_true')
    a = p.parse_args()
    if a.workers < 1:
        p.error('workers must be positive')
    jobs, missing = inventory(a.work, a.pilot)
    a.out.mkdir(parents=True, exist_ok=False)
    ref_pair = load_reference(a.post)
    print(f'Configurations: {len(jobs)} available, {len(missing)} missing/ambiguous', flush=True)
    top, primary_rows = {}, []
    errors = list(missing)
    # Fork shares read-only oracle lookup on Linux; no repeated FASTQ/BAM reading.
    with (a.out/'arm_metrics.tsv').open('w',newline='') as f, mp.get_context('fork').Pool(a.workers) as pool:
        writer = None
        for done, (job, result, error) in enumerate(pool.imap_unordered(safe_scan,jobs,chunksize=1),1):
            if error:
                errors.append((job[0],error)); print(f'ERROR {job[0]}: {error}',flush=True)
            else:
                rows, masks = result
                if writer is None:
                    writer = csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n'); writer.writeheader()
                writer.writerows(rows); f.flush()
                row = rows[PRIMARY]
                primary_rows.append(row)
                key = (row['arm'],row['mapper'])
                if key not in top or rank(row)>rank(top[key][0]):
                    top[key] = row,masks
            if done % 10 == 0 or done == len(jobs):
                print(f'{done}/{len(jobs)} complete, {len(errors)} errors/missing',flush=True)
    primary_rows.sort(key=lambda r:(r['arm'], -r['f025'], -r['f025_all_retained'], -r['tp'], r['config']))
    write_rows(a.out/'ranking_k1.tsv',primary_rows)
    write_rows(a.out/'top_per_mapper.tsv',[top[key][0] for key in sorted(top)])
    pairs = []
    for rm, dm in product(MAPPERS,repeat=2):
        if ('rna',rm) not in top or ('dna',dm) not in top:
            continue
        rr,(rs,rc,rt) = top['rna',rm]
        dr,(ds,dc,dt) = top['dna',dm]
        retained = (rs & ds).bit_count()
        comp = (rc & dc).bit_count()
        tp = (rt & dt).bit_count()
        pairs.append(dict(rna_config=rr['config'],dna_config=dr['config'],rna_mapper=rm,dna_mapper=dm,
                          ref_unique=ref_pair,input_pairs=N,retained=retained,comparable=comp,
                          outside_hamming=retained-comp,**metrics(tp,comp,ref_pair),
                          confirmed_fraction_all=tp/retained if retained else 0.0,
                          f025_all_retained=metrics(tp,retained,ref_pair)['f025']))
    pairs.sort(key=lambda r:(-r['f025'],-r['f025_all_retained'],-r['tp'],r['rna_config'],r['dna_config']))
    write_rows(a.out/'top_pairs_k1.tsv',pairs)
    with (a.out/'errors.tsv').open('w') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n'); w.writerow(('config','error')); w.writerows(errors)
    status = dict(status='PASS' if not errors else 'PARTIAL',pilot=a.pilot,expected_configurations=len(jobs)+len(missing),
                  analyzed=len(primary_rows),errors=len(errors),ref_pairs_k1=ref_pair,
                  coordinate_policy='RC 1-based inclusive to oracle 0-based half-open; strip chr',
                  ranking='F0.25 on Hamming-compatible predictions; recall denominator all oracle unique reads',
                  fixed_filter='existing RC NM + softclip <= 1, not re-filtered for different oracle k',
                  zero_prediction_precision=0)
    (a.out/'summary.json').write_text(json.dumps(status,indent=2)+'\n')
    if primary_rows:
        plots(a.out,primary_rows)
    print(json.dumps(status),flush=True)
    return 1 if errors else 0

if __name__=='__main__':
    raise SystemExit(main())
