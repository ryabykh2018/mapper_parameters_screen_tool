# Whole-genome exhaustive mapping

The synthetic validation runner is not a production mapper. This directory starts with an input audit; sampling and mapping will be implemented after the audit and full-genome parameter checks.

From the repository root (Python 3 with PyYAML installed):

```bash
ROOT=/mnt/scratch/rnachrom/ryabykh2018/mapping_study/results
python3 exhaustive_mapping/production/check_inputs.py \
    --datasets configs/datasets.yaml \
    --config configs/exhaustive_mapping.yaml \
    --dataset GRID-seq_Sus_scrofa \
    --out "$ROOT/ATA/GRID-seq_Sus_scrofa/exhaustive_mapping/input_audit.json"
```

The report includes per-arm record counts, exact ID set/order agreement, length and N distributions, distinct sequence counts, reference contig lengths and alphabet checks. FASTQ IDs are not rewritten. No reads are filtered or sampled at this stage. A pairing discrepancy blocks further sampling until the ID correspondence is established. Reads outside the validated range are reported, not discarded.

The two config files separate dataset paths from mapping settings. Resource limits, max-hits and repeat-length are deliberately unset until verified for the full genome. The proposed sampling sizes are nominal; when the requested size exceeds available pairs, the actual size is recorded as the full input.
