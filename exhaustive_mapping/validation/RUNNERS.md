# Automated all-mapper validation

Run from the repository's exhaustive_mapping directory after generating fixture_seed42 and all oracle files.

```bash
python3 -m unittest discover -s tests -v
WORK=/mnt/scratch/rnachrom/ryabykh2018/mapping_study/results/validation/fixture_seed42

python3 validation/run_mrsfast_validation.py \
  --fixture "$WORK" --out-dir "$WORK/mrsfast/ws8_run01"

python3 validation/run_razers3_validation.py \
  --fixture "$WORK" --out-dir "$WORK/razers3/pigeonhole_run01"
```

Do not run with set -e unless you handle exit code 1: both wrappers continue through the matrix and return 1 if any configuration has FAIL or ERROR. Each output directory must be new. Use --lengths 24 --mismatches 0 1 2 for a small smoke run (choose another output directory). For additional RazerS tests use --filter swift, again with a separate output directory.

Default: 16 lengths × 3 mismatch thresholds, four threads. mrsFAST ws=8: 32 runs, 16 UNSUPPORTED rows due to L < (k+1)*ws, verified in upstream source (Reads.c); installed build behavior not yet measured for those skipped cases. RazerS pigeonhole: all 48 runs attempted. For k=0 identity=100; k>0 identity=100*(1-(k+0.5)/L), strictly between the identity of k and k+1 mismatches. This assumes RazerS accepts hits based on full-length identity or truncates the error budget downwards; if the program uses different rounding, the comparator exposes discrepancies. The hit cap is 2*sum(contig lengths)+1; repeat cutoff is greater than every contig length. No single-strand, best-only, or gap/clip modes.

Each experiment has manifest.json (input and executable SHA256, git revision, settings), version/help logs, index logs for mrsFAST, a validation_summary.tsv and L{length}_k{k}/ folders containing exact argv, raw SAM, stdout/stderr, runtime, result.json and comparison tables. For mrsFAST the index is generated beside a private copy of reference.fa; the shared fixture is not modified. The default per-command timeout is 300 s, configurable with --timeout.

PASS means exact agreement of hit sets and no invalid records; duplicate SAM hits are counted separately. FAIL means discrepancies. ERROR means index/mapping/comparator failure. UNSUPPORTED is a skipped configuration, not a mapper result. Empty SAM with successful exit is still compared to the oracle; nonzero exit or absent SAM is ERROR. Runtime here is wall-clock for mapping, not production benchmarking. No RAM measurement yet.

Please send the two validation_summary.tsv files. Keep full results on the server, not in Git. If ERROR or FAIL occurs, retain corresponding logs and comparison files for diagnosis.

## Extended validation (separate fixtures)

From exhaustive_mapping/ (Bash):

```bash
ROOT=/mnt/scratch/rnachrom/ryabykh2018/mapping_study/results/validation
for SEED in 43 44; do
    WORK="$ROOT/positions_seed${SEED}"
    python3 validation/generate_test_data.py --out-dir "$WORK/input" \
        --seed "$SEED" --background-length 256 --reads-per-length 12 --all-positions || break
    for L in $(seq 12 27); do
        python3 validation/brute_force_mapping.py --reference "$WORK/input/reference.fa" \
            --reads "$WORK/input/reads_${L}.fastq" --max-mismatches 2 \
            --out-dir "$WORK/oracle/L${L}" || break 2
    done
    python3 validation/run_mrsfast_validation.py --fixture "$WORK" --out-dir "$WORK/mrsfast/ws8_run01"
    python3 validation/run_razers3_validation.py --fixture "$WORK" --out-dir "$WORK/razers3/pigeonhole_run01"
done
```

Each length has all 0/1/2-position patterns on one planted template, one deterministic alternative nucleotide per position, plus reverse complements and a 3-mismatch control, in addition to the 12 standard cases. This covers positional combinations but not all substitution alleles or all possible sequences. The oracle still searches the whole reference. Two seeds test sensitivity to sequence context. Preserve results even if a runner exits 1.

Separate N-policy experiment:

```bash
WORK="$ROOT/fixture_N_seed45"
python3 validation/generate_test_data.py --out-dir "$WORK/input" \
    --seed 45 --reads-per-length 100 --with-n-spacers
for L in $(seq 12 27); do
    python3 validation/brute_force_mapping.py --reference "$WORK/input/reference.fa" \
        --reads "$WORK/input/reads_${L}.fastq" --max-mismatches 2 \
        --out-dir "$WORK/oracle/L${L}" || break
done
python3 validation/run_mrsfast_validation.py --fixture "$WORK" --out-dir "$WORK/mrsfast/ws8_run01" --allow-reference-n
python3 validation/run_razers3_validation.py --fixture "$WORK" --out-dir "$WORK/razers3/pigeonhole_run01" --allow-reference-n
```

The N fixture adds N spacers and near-exact copies with one/two Ns. For the original fixture reads remain ACGT. The current oracle counts N on either side as one mismatch per position, including N-N. Results generated before the policy change used an exclusion rule and must not be compared with the new oracle. To repeat the existing fixture without overwriting history, create a new work directory with a symlink to the previous input directory, regenerate the oracle, and run both mappers.

All new comparisons also save duplicate_hits.tsv (oriented locus and additional copies). To inspect earlier RazerS duplicates, rerun compare_alignments.py on the existing SAM using a new --out-dir, e.g. L24_k0/comparison_duplicate_audit; no remapping necessary. The original comparison and summary remain unchanged.

## Final N-policy validation (reference and reads)

Use a fresh fixture, retaining the same seed and reference settings as fixture_N_seed45. The generator appends N reads without consuming random numbers; the original ACGT reads remain unchanged. Includes all one/two N position patterns and reverse complements, one N plus one defined substitution at distinct positions, and a three-N negative control. Do not use --match-N with RazerS. N-N costs one, not two.

```bash
ROOT=/mnt/scratch/rnachrom/ryabykh2018/mapping_study/results/validation
WORK="$ROOT/fixture_N_seed45_both"
python3 validation/generate_test_data.py --out-dir "$WORK/input" \
    --seed 45 --with-n-spacers --with-n-reads
cmp "$ROOT/fixture_N_seed45/input/reference.fa" "$WORK/input/reference.fa"
for L in $(seq 12 27); do
    python3 validation/brute_force_mapping.py --reference "$WORK/input/reference.fa" \
        --reads "$WORK/input/reads_${L}.fastq" --max-mismatches 2 \
        --out-dir "$WORK/oracle/L${L}" || break
done
python3 validation/run_mrsfast_validation.py --fixture "$WORK" --out-dir "$WORK/mrsfast/ws8_run01" --allow-reference-n --allow-read-n
python3 validation/run_razers3_validation.py --fixture "$WORK" --out-dir "$WORK/razers3/pigeonhole_run01" --allow-reference-n --allow-read-n
```

No prior ACGT-only experiment needs repeating. If FAIL occurs inspect missing_hits.tsv, invalid_records.tsv and read_cases.tsv. Strict NM/CIGAR checks stay unchanged; distinguish mapper-specific reporting from missing loci.
