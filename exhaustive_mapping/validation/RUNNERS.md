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
