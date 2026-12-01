#!/usr/bin/env python3
"""Generate a deterministic artificial reference and length-stratified reads."""
import argparse
import csv
import json
from itertools import combinations
import random
from pathlib import Path
from brute_force_mapping import reverse_complement


def random_seq(rng, length):
    return ''.join(rng.choices('ACGT', k=length))


def mutate(rng, seq, n):
    seq = list(seq)
    for pos in rng.sample(range(len(seq)), n):
        seq[pos] = rng.choice([b for b in 'ACGT' if b != seq[pos]])
    return ''.join(seq)


def positional_cases(template, max_mismatches=2):
    """One deterministic substitution allele per site; all positional patterns, both strands."""
    size = len(template)
    for k in range(max_mismatches + 1):
        for positions in combinations(range(size), k):
            mutated = list(template)
            for pos in positions:
                mutated[pos] = 'CGTA'['ACGT'.index(mutated[pos])]
            seq = ''.join(mutated)
            label = f'positions_{k}mm_' + (','.join(str(p+1) for p in positions) or 'none')
            yield label + '_forward', seq
            yield label + '_reverse', reverse_complement(seq)
    # Negative control at the planted source locus.
    mutated = list(template)
    positions = (0, size//2, size-1) if max_mismatches == 2 else (0, size//3, 2*size//3, size-1)
    for pos in positions:
        mutated[pos] = 'CGTA'['ACGT'.index(mutated[pos])]
    seq = ''.join(mutated)
    yield f'positions_{max_mismatches+1}mm_forward', seq
    yield f'positions_{max_mismatches+1}mm_reverse', reverse_complement(seq)


def n_cases(template, max_mismatches=2):
    """All N position patterns, mixed errors and a negative control, both strands."""
    size = len(template)
    def pair(label, seq):
        return [(label + '_forward', seq), (label + '_reverse', reverse_complement(seq))]
    for k in range(1, max_mismatches + 1):
        for positions in combinations(range(size), k):
            seq = list(template)
            for pos in positions:
                seq[pos] = 'N'
            label = f'read_{k}N_' + ','.join(str(p+1) for p in positions)
            yield from pair(label, ''.join(seq))
    seq = list(template)
    positions = (0, size//2, size-1) if max_mismatches == 2 else (0, size//3, 2*size//3, size-1)
    for pos in positions:
        seq[pos] = 'N'
    yield from pair(f'read_{max_mismatches+1}N', ''.join(seq))
    for pos in range(size):
        seq = list(template)
        seq[pos] = 'N'
        other = (pos + size//2) % size
        seq[other] = 'CGTA'['ACGT'.index(seq[other])]
        yield from pair(f'read_1N_1mm_{pos+1}_{other+1}', ''.join(seq))
        if max_mismatches == 3:
            # Representative mixed triples (not exhaustive over N/substitution assignments).
            third = (pos + size//3) % size
            seq[third] = 'CGTA'['ACGT'.index(template[third])]
            yield from pair(f'read_1N_2mm_{pos+1}_{other+1}_{third+1}', ''.join(seq))
            seq[other] = 'N'
            yield from pair(f'read_2N_1mm_{pos+1}_{other+1}_{third+1}', ''.join(seq))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out-dir', type=Path, required=True)
    p.add_argument('--seed', type=int, default=42)
    p.add_argument('--min-length', type=int, default=12)
    p.add_argument('--max-length', type=int, default=27)
    p.add_argument('--reads-per-length', type=int, default=100)
    p.add_argument('--with-n-spacers', action='store_true', help='Separate technical test of ambiguous reference bases')
    p.add_argument('--all-positions', action='store_true', help='Add every substitution position pattern up to --max-case-mismatches, both strands')
    p.add_argument('--background-length', type=int, default=5000, help='Random bases per contig before planted motifs')
    p.add_argument('--with-n-reads', action='store_true', help='Append all N position patterns up to --max-case-mismatches, mixed and negative controls')
    p.add_argument('--max-case-mismatches', type=int, choices=[2, 3], default=2)
    args = p.parse_args()
    if not 4 <= args.min_length <= args.max_length <= 100 or args.reads_per_length < 12:
        p.error('Require lengths 4..100 and at least 12 reads per length')
    if args.background_length < args.max_length:
        p.error('Background length must be at least max-length')
    rng = random.Random(args.seed)
    out = args.out_dir
    out.mkdir(parents=True, exist_ok=True)
    # Use ACGT reference by default; ambiguous spacers are a separate technical test.
    def spacer():
        return 'NNN' if args.with_n_spacers else random_seq(rng, 3)

    def block(parts):
        return ''.join(spacer() + part for part in parts)
    ref = {'chrA': random_seq(rng, args.background_length), 'chrB': random_seq(rng, args.background_length)}
    targets = {}
    for size in range(args.min_length, args.max_length + 1):
        motif = random_seq(rng, size)
        near1, near2 = mutate(rng, motif, 1), mutate(rng, motif, 2)
        exact_unique = random_seq(rng, size)
        palindrome = random_seq(rng, size // 2)
        palindrome += reverse_complement(palindrome)
        ref['chrA'] += block((motif, near1, exact_unique, 'A' * (size + 3), palindrome))
        decoys = ()
        if args.with_n_spacers:
            middle = size // 2
            decoys = (exact_unique[:middle] + 'N' + exact_unique[middle+1:],
                      'N' + exact_unique[1:-1] + 'N')
            if args.max_case_mismatches == 3:
                for positions in ((0, middle, size-1), (0, size//3, 2*size//3, size-1)):
                    seq = list(exact_unique)
                    for pos in positions:
                        seq[pos] = 'N'
                    decoys += (''.join(seq),)
        ref['chrB'] += block((motif, reverse_complement(motif), *decoys, near2))
        targets[size] = (motif, near1, near2, exact_unique, palindrome)
    with (out / 'reference.fa').open('x') as f:
        for name, seq in ref.items():
            f.write(f'>{name}\n')
            for i in range(0, len(seq), 80):
                f.write(seq[i:i+80] + '\n')
    n_reads = 0
    with (out / 'read_cases.tsv').open('x', newline='') as cf:
        cases = csv.writer(cf, delimiter='\t', lineterminator='\n')
        cases.writerow(('read_id', 'length', 'generation_case'))
        for size, (motif, near1, near2, unique, palindrome) in targets.items():
            pool = [('repeated', motif), ('near1', near1), ('near2', near2), ('planted', unique),
                    ('reverse', reverse_complement(unique)), ('mutated1', mutate(rng, unique, 1)),
                    ('mutated2', mutate(rng, unique, 2)), ('overlap', 'A'*size),
                    ('contig_start', ref['chrA'][:size]), ('contig_end', ref['chrB'][-size:]),
                    ('random', random_seq(rng, size)),
                    ('palindrome' if size % 2 == 0 else 'random', palindrome if size % 2 == 0 else random_seq(rng, size))]
            while len(pool) < args.reads_per_length:
                source = rng.choice(list(ref.values()))[:args.background_length]
                start = rng.randrange(len(source) - size + 1)
                seq = source[start:start + size]
                n = len(pool) % 4
                pool.append((f'background_{n}mm' if n < 3 else 'random', mutate(rng, seq, n) if n < 3 else random_seq(rng, size)))
            if args.all_positions:
                pool.extend(positional_cases(unique, args.max_case_mismatches))
            if args.with_n_reads:
                pool.extend(n_cases(unique, args.max_case_mismatches))
            n_reads += len(pool)
            with (out / f'reads_{size}.fastq').open('x') as fq:
                for i, (case, seq) in enumerate(pool, 1):
                    rid = f'L{size}_{i:04d}'
                    fq.write(f'@{rid}\n{seq}\n+\n' + 'I'*size + '\n')
                    cases.writerow((rid, size, case))
    with (out / 'manifest.json').open('x') as f:
        json.dump({**vars(args), 'out_dir': str(out), 'reference_length': sum(map(len, ref.values())), 'n_reads': n_reads}, f, indent=2)
    print(f'Generated {n_reads} reads')


if __name__ == '__main__':
    main()
