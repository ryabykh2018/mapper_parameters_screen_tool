# SAM validation

Run from exhaustive_mapping/. Keep outputs outside the repository.

```bash
python3 -m unittest discover -s tests -v
WORK=/mnt/scratch/rnachrom/ryabykh2018/mapping_study/results/validation/fixture_seed42
python3 validation/generate_test_data.py --out-dir "$WORK/input"
for L in $(seq 12 27); do
  python3 validation/brute_force_mapping.py \
    --reference "$WORK/input/reference.fa" \
    --reads "$WORK/input/reads_${L}.fastq" \
    --max-mismatches 2 --out-dir "$WORK/oracle/L${L}" || break
done
```

After a successful mapper run, compare its single-length SAM against the corresponding oracle. Example for a 24 nt run allowing two substitutions:

```bash
python3 validation/compare_alignments.py \
  --reference "$WORK/input/reference.fa" \
  --reads "$WORK/input/reads_24.fastq" \
  --oracle-dir "$WORK/oracle/L24" \
  --sam "$WORK/mrsfast/L24_k2/alignments.sam" \
  --max-mismatches 2 \
  --out-dir "$WORK/mrsfast/L24_k2/comparison"
```

The SAM path is illustrative; mapper-specific wrappers are not yet implemented. Run comparison only after confirming mapper exit status, input identity and requested parameters. The comparator itself cannot establish that an empty SAM came from a completed mapper run. It reads text SAM, not BAM. All reads must have the same length. Oracle directory must contain hits.tsv and status.tsv generated for the identical inputs with at least the requested mismatch tolerance.

Outputs: normalized_hits.tsv, missing_hits.tsv, extra_hits.tsv, invalid_records.tsv, per_read.tsv, summary.tsv. Exit code 0 = PASS, 1 = discrepancy (tables retained); malformed inputs or existing output directory raise an error. Duplicate hits are counted but do not affect set equality. Missing NM is accepted because Hamming distance is recomputed. Supplementary alignments, gaps/clipping/splicing, out-of-range hits, invalid sequences, inconsistent NM or explicit CIGAR operations are errors. Records beyond k are reported as invalid rather than silently filtered. Unmapped SAM records may be absent. N in the reference or read counts as one mismatch per position, including N-N. Other symbols are unsupported.

The scientific report lives at ../docs/research/01_all_mapper_validation.md relative to exhaustive_mapping/.
