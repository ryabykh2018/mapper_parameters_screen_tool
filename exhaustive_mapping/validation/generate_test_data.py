#!/usr/bin/env python3
"""Generate a deterministic artificial reference and length-stratified reads."""
import argparse
import csv
import json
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


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out-dir', type=Path, required=True)
    p.add_argument('--seed', type=int, default=42)
    p.add_argument('--min-length', type=int, default=12)
    p.add_argument('--max-length', type=int, default=27)
    p.add_argument('--reads-per-length', type=int, default=100)
    p.add_argument('--with-n-spacers', action='store_true', help='Separate technical test of ambiguous reference bases')
    args = p.parse_args()
    if not 4 <= args.min_length <= args.max_length <= 100 or args.reads_per_length < 12:
        p.error('Require lengths 4..100 and at least 12 reads per length')
    rng = random.Random(args.seed)
    out = args.out_dir
    out.mkdir(parents=True, exist_ok=True)
    # Use ACGT reference by default; ambiguous spacers are a separate technical test.
    def spacer():
        return 'NNN' if args.with_n_spacers else random_seq(rng, 3)

    def block(parts):
        return ''.join(spacer() + part for part in parts)
    ref = {'chrA': random_seq(rng, 5000), 'chrB': random_seq(rng, 5000)}
    targets = {}
    for size in range(args.min_length, args.max_length + 1):
        motif = random_seq(rng, size)
        near1, near2 = mutate(rng, motif, 1), mutate(rng, motif, 2)
        exact_unique = random_seq(rng, size)
        palindrome = random_seq(rng, size // 2)
        palindrome += reverse_complement(palindrome)
        ref['chrA'] += block((motif, near1, exact_unique, 'A' * (size + 3), palindrome))
        ref['chrB'] += block((motif, reverse_complement(motif), near2))
        targets[size] = (motif, near1, near2, exact_unique, palindrome)
    with (out / 'reference.fa').open('x') as f:
        for name, seq in ref.items():
            f.write(f'>{name}\n')
            for i in range(0, len(seq), 80):
                f.write(seq[i:i+80] + '\n')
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
                source = rng.choice(list(ref.values()))[:5000]
                start = rng.randrange(len(source) - size + 1)
                seq = source[start:start + size]
                n = len(pool) % 4
                pool.append((f'background_{n}mm' if n < 3 else 'random', mutate(rng, seq, n) if n < 3 else random_seq(rng, size)))
            with (out / f'reads_{size}.fastq').open('x') as fq:
                for i, (case, seq) in enumerate(pool, 1):
                    rid = f'L{size}_{i:04d}'
                    fq.write(f'@{rid}\n{seq}\n+\n' + 'I'*size + '\n')
                    cases.writerow((rid, size, case))
    with (out / 'manifest.json').open('x') as f:
        json.dump({**vars(args), 'out_dir': str(out), 'reference_length': sum(map(len, ref.values()))}, f, indent=2)
    print(f'Generated {len(targets) * args.reads_per_length} reads')


if __name__ == '__main__':
    main()
