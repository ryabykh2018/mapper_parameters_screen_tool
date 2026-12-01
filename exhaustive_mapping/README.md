# Synthetic all-mapper validation

Validate exhaustive ungapped mapping for short RNA/DNA fragments (12–27 nt, 0–2 mismatches). The independent oracle enumerates both strands; N on either side, including N–N, costs one mismatch. Only ACGTN is accepted. See the [scientific report](../docs/research/01_all_mapper_validation.md) and [validation summary](../docs/research/validation_summary.tsv).

## Requirements

Python 3.8+ (standard library), Bash, Conda; mrsFAST-Ultra 3.4.2 and RazerS 3.5.12. Install separately:

```bash
mkdir -p "$HOME/tools"
for spec in mrsfast=3.4.2 razers3=3.5.12; do
    conda create -y -p "$HOME/tools/${spec%%=*}" --override-channels \
        -c conda-forge -c bioconda --strict-channel-priority "$spec" || exit 1
done
```

The runner defaults to ~/tools/<mapper>/bin/<mapper>; override with --exe. Preserve `conda list --explicit -p <prefix>` with the experiment.

## Reproduce the four fixtures

From the repository's exhaustive_mapping directory. Use a **new** results directory outside Git. Each command creates new files; do not overwrite previous experiments.

```bash
python3 -m unittest discover -s tests -v
ROOT=/mnt/scratch/rnachrom/ryabykh2018/mapping_study/results/validation_reproduction
mkdir -p "$ROOT"

python3 validation/generate_test_data.py --out-dir "$ROOT/fixture_seed42/input" --seed 42
for SEED in 43 44; do
    python3 validation/generate_test_data.py --out-dir "$ROOT/positions_seed${SEED}/input" \
        --seed "$SEED" --background-length 256 --reads-per-length 12 --all-positions || exit 1
done
python3 validation/generate_test_data.py --out-dir "$ROOT/fixture_N_seed45_both/input" \
    --seed 45 --with-n-spacers --with-n-reads

for FIXTURE in fixture_seed42 positions_seed43 positions_seed44 fixture_N_seed45_both; do
    WORK="$ROOT/$FIXTURE"
    for L in $(seq 12 27); do
        python3 validation/brute_force_mapping.py \
            --reference "$WORK/input/reference.fa" --reads "$WORK/input/reads_${L}.fastq" \
            --max-mismatches 2 --out-dir "$WORK/oracle/L${L}" || exit 1
    done
    N_FLAGS=()
    if [[ "$FIXTURE" == fixture_N_seed45_both ]]; then
        N_FLAGS=(--allow-reference-n --allow-read-n)
    fi
    for MAPPER in mrsfast razers3; do
        python3 validation/validation_runner.py "$MAPPER" \
            --fixture "$WORK" --out-dir "$WORK/$MAPPER/run01" "${N_FLAGS[@]}"
        # Exit 1 denotes FAIL or ERROR; inspect the summary (mrsFAST N FAIL is expected).
    done
done
```

Defaults: 4 threads, lengths 12–27, k=0,1,2, timeout 300 s per subprocess. The runner also accepts k=3; mrsFAST with ws=8 cannot support it below 32 nt. Use --lengths 24 --mismatches 0 1 2 for a smoke test with a new output directory. The runner supports --ws (mrsFAST, default 8), --filter (RazerS, default pigeonhole). Parameters are for small synthetic references, not whole-genome runs.

## Additional k=3 validation (RazerS only)

Generate two new fixtures with seeds 46 (ACGT) and 47 (ACGTN). For each length, include all 0–3 substitution position patterns with one deterministic alternative per site, both strands, and a four-substitution negative control. The ACGTN fixture additionally includes all 1–3 N position patterns, selected mixed patterns, a four-N control, and reference copies with 1–4 Ns. The default generator behavior and earlier fixtures are unchanged.

```bash
ROOT=/mnt/scratch/rnachrom/ryabykh2018/mapping_study/results/validation
(
set -e
for SEED in 46 47; do
    WORK="$ROOT/k3_seed${SEED}"
    N_GEN=()
    N_RUN=()
    if [[ "$SEED" == 47 ]]; then
        N_GEN=(--with-n-spacers --with-n-reads)
        N_RUN=(--allow-reference-n --allow-read-n)
    fi
    python3 validation/generate_test_data.py --out-dir "$WORK/input" \
        --seed "$SEED" --background-length 256 --reads-per-length 12 \
        --all-positions --max-case-mismatches 3 "${N_GEN[@]}"
    for L in $(seq 12 27); do
        python3 validation/brute_force_mapping.py \
            --reference "$WORK/input/reference.fa" --reads "$WORK/input/reads_${L}.fastq" \
            --max-mismatches 3 --out-dir "$WORK/oracle/L${L}"
    done
    python3 validation/validation_runner.py razers3 --fixture "$WORK" \
        --out-dir "$WORK/razers3/run01" --mismatches 3 "${N_RUN[@]}" || {
        echo "Inspect $WORK/razers3/run01/validation_summary.tsv"
        test -s "$WORK/razers3/run01/validation_summary.tsv" || exit 1
    }
done
)
```

This tests the k=3 hit set (including hits with 0–2 mismatches) without repeating the previous parameter matrix. Retain all comparisons, including FAIL. A four-error control must not hit its planted source locus; other valid hits are allowed.

## Native RazerS output validation

The SAM writer can realign ungapped hits with indels. Keep strict SAM comparisons unchanged. The native format passed all 32 k=3 checks (seeds 46 and 47). To reproduce this result, repeat the k=3 fixtures using `--output-format razers` and a fresh output directory. The comparator checks both coordinate spans and recomputes mismatch count, then verifies the rounded identity. Native files have no CIGAR or NM tags. Native output passed all 224 checks (k=0–3) and is preferred for further benchmarking. Deduplication remains necessary.

```bash
ROOT=/mnt/scratch/rnachrom/ryabykh2018/mapping_study/results/validation
for SEED in 46 47; do
    WORK="$ROOT/k3_seed${SEED}"
    N_FLAGS=()
    if [[ "$SEED" == 47 ]]; then
        N_FLAGS=(--allow-reference-n --allow-read-n)
    fi
    python3 validation/validation_runner.py razers3 --fixture "$WORK" \
        --out-dir "$WORK/razers3/native_run01" --mismatches 3 \
        --output-format razers "${N_FLAGS[@]}"
done
```

To reproduce native output for k=0–2 on the four original fixtures:

```bash
ROOT=/mnt/scratch/rnachrom/ryabykh2018/mapping_study/results/validation
for FIXTURE in fixture_seed42 positions_seed43 positions_seed44 fixture_N_seed45_both; do
    WORK="$ROOT/$FIXTURE"
    N_FLAGS=()
    if [[ "$FIXTURE" == fixture_N_seed45_both ]]; then
        N_FLAGS=(--allow-reference-n --allow-read-n)
    fi
    python3 validation/validation_runner.py razers3 --fixture "$WORK" \
        --out-dir "$WORK/razers3/native_run01" --mismatches 0 1 2 \
        --output-format razers "${N_FLAGS[@]}"
done
```

## Outputs

- Input: reference.fa, reads_<length>.fastq, read_cases.tsv, manifest.json.
- Oracle: hits.tsv and status.tsv, zero-based half-open coordinates; every input read represented at every threshold.
- Mapper: manifest.json with SHA256, Git revision, version and parameters; command, execution logs, SAM or .razers, validation_summary.tsv and comparison tables per length/k.
- Comparator: exact oriented hit sets, missing/extra/invalid/duplicate records, per-read and aggregate statistics. A missing NM is accepted, an inconsistent NM is rejected. Duplicates are counted separately; unmapped IDs remain in the denominator.
- PASS: no missing/extra/invalid records; FAIL: disagreement; ERROR: execution/comparison failure; UNSUPPORTED: not run. Expected mrsFAST N–N disagreement is retained as FAIL, not silently normalized.

Standalone comparison: `python3 validation/compare_alignments.py --reference REF --reads FASTQ --oracle-dir ORACLE --sam SAM --max-mismatches K --out-dir NEW_DIR`. Keep raw outputs outside Git. The committed summary contains selected scientific columns from the six fixtures, including both SAM and native output for k=0–3; the output_format column distinguishes them. Timing and paths are omitted. Historical exclusion-of-N experiment is not part of the final model.
