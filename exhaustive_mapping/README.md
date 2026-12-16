# Synthetic all-mapper validation

Validation of full-length ungapped mapping of 12–27 nt reads with 0–3 mismatches. N on either side (including N–N) counts as one mismatch per position. See the [scientific report](../docs/research/01_all_mapper_validation.md) and [results](../docs/research/validation_summary.tsv).

## Installation

Requirements: Bash, Python 3.8+ (standard library), Conda.

```bash
mkdir -p "$HOME/tools"
for spec in mrsfast=3.4.2 razers3=3.5.12; do
    conda create -y -p "$HOME/tools/${spec%%=*}" --override-channels \
        -c conda-forge -c bioconda --strict-channel-priority "$spec" || exit 1
done
```

RazerS 3.5.12 uses SeqAn 2.5.2 in the tested build. The runner defaults to ~/tools/<mapper>/bin/<mapper>; override with --exe. Keep `conda list --explicit -p <prefix>` for exact environment provenance.

## Reproduce validation

From the repository root, run `cd exhaustive_mapping`. Use a fresh results directory outside Git. The following reproduces six fixtures and both tested output formats (640 summary rows, including skipped combinations). It preserves expected FAIL results and stops on execution errors.

```bash
(
set -e
python3 -m unittest discover -s tests -v
ROOT=/mnt/scratch/rnachrom/ryabykh2018/mapping_study/results/validation_reproduction
mkdir "$ROOT"

for SEED in 42 43 44 45 46 47; do
    GEN=()
    N_FLAGS=()
    KS=(0 1 2)
    MAX_K=2
    case "$SEED" in
        42) FIXTURE=fixture_seed42 ;;
        43|44)
            FIXTURE=positions_seed${SEED}
            GEN=(--background-length 256 --reads-per-length 12 --all-positions) ;;
        45)
            FIXTURE=fixture_N_seed45_both
            GEN=(--with-n-spacers --with-n-reads)
            N_FLAGS=(--allow-reference-n --allow-read-n) ;;
        46|47)
            FIXTURE=k3_seed${SEED}
            GEN=(--background-length 256 --reads-per-length 12
                 --all-positions --max-case-mismatches 3)
            KS=(3)
            MAX_K=3
            if [[ "$SEED" == 47 ]]; then
                GEN+=(--with-n-spacers --with-n-reads)
                N_FLAGS=(--allow-reference-n --allow-read-n)
            fi ;;
    esac
    WORK="$ROOT/$FIXTURE"
    python3 validation/generate_test_data.py \
        --out-dir "$WORK/input" --seed "$SEED" "${GEN[@]}"
    for L in $(seq 12 27); do
        python3 validation/brute_force_mapping.py \
            --reference "$WORK/input/reference.fa" \
            --reads "$WORK/input/reads_${L}.fastq" \
            --max-mismatches "$MAX_K" --out-dir "$WORK/oracle/L${L}"
    done

    run_mapper() {
        local MAPPER="$1" FORMAT="$2" OUT="$WORK/$1/$2"
        local RC=0
        python3 validation/validation_runner.py "$MAPPER" \
            --fixture "$WORK" --out-dir "$OUT" --mismatches "${KS[@]}" \
            --output-format "$FORMAT" "${N_FLAGS[@]}" || RC=$?
        if [[ "$RC" != 0 ]]; then
            # A strict comparison FAIL is expected for mrsFAST with N and RazerS SAM k=3.
            [[ "$RC" == 1 ]] && test -s "$OUT/validation_summary.tsv" || return 1
            python3 - "$OUT/validation_summary.tsv" <<'PY'
import csv
import sys
with open(sys.argv[1]) as f:
    rows = list(csv.DictReader(f, delimiter='\t'))
assert rows and all(r['status'] in ('PASS', 'FAIL', 'UNSUPPORTED') for r in rows)
PY
        fi
    }

    if [[ "$MAX_K" == 2 ]]; then
        run_mapper mrsfast sam
    fi
    run_mapper razers3 sam
    run_mapper razers3 razers
done
)
```

Defaults: 4 threads, lengths 12–27, timeout 300 s per subprocess. For a small test use `--lengths 24` and a fresh output directory. mrsFAST uses ws=8 and skips L < (k+1)·ws. RazerS uses pigeonhole, 100% recognition rate, no gaps, and a percent-identity threshold between k and k+1 mismatches. The runner sets a hit cap above the number of possible oriented windows and a repeat-length threshold above the longest synthetic contig. These settings are validated on small synthetic references, not whole genomes.

## Results and output

- Preferred RazerS output: `--output-format razers` (224/224 PASS). SAM is retained for historical comparisons; its writer can introduce indels into CIGAR during output. Deduplicate oriented hits in either format.
- `validation_summary.tsv` records each length/threshold, PASS/FAIL/ERROR/UNSUPPORTED, hit counts, duplicate counts and uniqueness disagreements. The committed summary distinguishes output formats and retains all strict comparison failures. UNSUPPORTED rows are not executed tests.
- Each run stores input/executable SHA256, Git revision, versions, commands, logs, raw alignments and comparison tables. Coordinates are zero-based half-open. Keep raw results outside Git.

Standalone comparison of an existing native RazerS file:

```bash
python3 validation/compare_alignments.py --reference REF --reads FASTQ \
    --oracle-dir ORACLE --razers ALIGNMENTS.razers --max-mismatches K --out-dir NEW_DIR
```

For SAM, replace `--razers ALIGNMENTS.razers` with `--sam ALIGNMENTS.sam`. Invalid records are retained, not silently corrected.

Source summaries: `validation_summary_mrsfast.tsv`, `validation_summary_razers3.tsv`, `extended_validation_summaries.tar.gz`, `N_validation_final.tar.gz`, `k3_validation.tar.gz`, `k3_native_validation.tar.gz`, `native_k0_k2_validation.tar.gz`. Diagnostic archives: `mrsfast_N_diagnostics.tar.gz`, `k3_diagnostics.tar.gz`. Earlier experiments using the discarded N-exclusion model are preserved in Git history and on the server, not included in final totals.
