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

The report includes per-arm record counts, normalized pair-ID set/order agreement, length and N distributions, distinct sequence counts, reference contig lengths and alphabet checks. FASTQ IDs are not rewritten. For GRID-seq_Sus_scrofa, pairing is configured by the numeric spot suffix of the exact expected RNA/DNA run accessions. The audit verifies the accession, unique suffixes, complete set agreement and order; biological correspondence still depends on the dataset's documented pairing provenance. For other datasets, exact IDs remain the default. No reads are filtered or sampled at this stage. A pairing discrepancy blocks further sampling until the ID correspondence is established. Reads outside the validated range are reported, not discarded.

The two config files separate dataset paths from mapping settings. Resource limits, max-hits and repeat-length are deliberately unset until verified for the full genome. The proposed sampling sizes are nominal; when the requested size exceeds available pairs, the actual size is recorded as the full input.


## Pilot preparation and cap check

Use one 10,000-pair pilot followed by the complete input (999,931 pairs for GRID-seq_Sus_scrofa). The pilot is a uniform random sample of paired record positions, seed 42, verified by normalized pair ID. Identical sequences are collapsed within each arm and length; pair_links.tsv retains both original read IDs and sequence IDs. Generated FASTQ qualities are placeholders for sequence-only RazerS mapping; do not use these files for quality-sensitive workflows.

```bash
ROOT=/mnt/scratch/rnachrom/ryabykh2018/mapping_study/results/ATA/GRID-seq_Sus_scrofa/exhaustive_mapping
python3 -m unittest discover -s exhaustive_mapping/production/tests -v
python3 exhaustive_mapping/production/prepare_reads.py \
    --datasets configs/datasets.yaml --config configs/exhaustive_mapping.yaml \
    --dataset GRID-seq_Sus_scrofa --size 10000 --out "$ROOT/pilot_10000/input"
python3 exhaustive_mapping/production/check_cap.py \
    --config configs/exhaustive_mapping.yaml --out "$ROOT/pilot_10000/cap_check"
```

The cap check compares independent k=0,1,2,3 runs and k=3-derived classifications against an uncapped brute-force oracle, including >100 equally best hits and one best plus >100 less accurate hits. No purge-ambiguous or distance-range restriction is enabled. The check validates classifications and unique oriented coordinates, not the completeness of multi-hit lists. The cap and k=3 reuse must also be checked on the real-genome pilot. Eight threads and a 64 GiB advisory RAM budget are proposed; no hard memory limit is enforced yet. The repeat-length threshold for the full genome will be derived from the audited longest contig. The production mapping runner is not implemented yet.
