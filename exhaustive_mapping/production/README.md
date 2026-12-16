# Whole-genome exhaustive mapping

The synthetic validation runner is not a production mapper. This directory implements input audit, sampling, pilot checks, adaptive Hamming classification and original-pair restoration. The GRID-seq Sus scrofa full-input run completed successfully; see [VALIDATION.md](../../VALIDATION.md).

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

The two config files separate dataset paths from mapping settings. Resource settings and the classification hit cap were exercised on GRID-seq Sus scrofa; the cap sensitivity check covered only one real-genome pilot group and does not prove general completeness. The proposed sampling sizes are nominal; when the requested size exceeds available pairs, the actual size is recorded as the full input.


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

The cap check compares independent k=0,1,2,3 runs and k=3-derived classifications against an uncapped brute-force oracle, including >100 equally best hits and one best plus >100 less accurate hits. No purge-ambiguous or distance-range restriction is enabled. The check validates classifications and unique oriented coordinates, not the completeness of multi-hit lists. The real-genome pilot compares independent thresholds and cap=100/1000 on RNA L18; this check completed with no classification disagreements. Baseline threads=8, adaptive production threads=24, advisory RSS budget=64 GiB and optional Linux RLIMIT_AS=80 GiB. The repeat-length threshold is derived from the audited longest contig. Full-input GRID-seq classification and restoration completed; see VALIDATION.md.


## Real-genome pilot

Run one arm/length group first, then the remaining groups after reviewing its summary. All runs are sequential and retain native alignments. Requires GNU /usr/bin/time. Run with LC_ALL=C so the GNU time report can be parsed.

```bash
ROOT=/mnt/scratch/rnachrom/ryabykh2018/mapping_study/results/ATA/GRID-seq_Sus_scrofa/exhaustive_mapping/pilot_10000
LC_ALL=C python3 exhaustive_mapping/production/run_pilot.py \
    --datasets configs/datasets.yaml --config configs/exhaustive_mapping.yaml \
    --dataset GRID-seq_Sus_scrofa --input "$ROOT/input" \
    --arm rna --length 18 --out "$ROOT/mapping/rna/L18"
```

The runner uses independent k=0,1,2,3 runs at max-hits=100 and a k=3 control at max-hits=1000. It independently recomputes mismatches, deduplicates oriented loci and compares both uniqueness classifications, unique coordinates and minimum mismatch counts. The control is a sensitivity check, not a full-genome oracle. A PASS does not guarantee exhaustive classification on every dataset. The 64 GiB budget is advisory; the runner stops subsequent runs if measured peak RSS exceeds it. GNU time measures each mapper process, not the later Python analysis. The configured RLIMIT_AS is an address-space limit, not a hard RSS or total-system-memory limit. The output directory must be new; failures retain completed outputs. Classification counts are per distinct sequence, not per contact.


## Adaptive classification (pilot, then full input)

Run k=0,1,2,3 in ascending order. Only unmapped and all-hits-unique reads proceed to the next threshold. For all-hits-multi reads, both classifications and minimum error count are already final. Reads with more N than k are known unmapped at that threshold. Each mapping is independently normalized using the existing strict native parser. Per-threshold classifications, oriented unique coordinates, commands, raw alignments and execution measurements are retained. Counts are for unique sequences; pair_links.tsv from prepare_reads.py restores original IDs.

Use the existing independent RNA L18 pilot as the control, without rerunning the expensive k=3 full pilot. Example from repository root:

```bash
ROOT=/mnt/scratch/rnachrom/ryabykh2018/mapping_study/results/ATA/GRID-seq_Sus_scrofa/exhaustive_mapping
LC_ALL=C python3 exhaustive_mapping/production/run_adaptive.py \
    --datasets configs/datasets.yaml --config configs/exhaustive_mapping.yaml \
    --dataset GRID-seq_Sus_scrofa --input "$ROOT/pilot_10000/input" \
    --arm rna --length 18 --threads 24 \
    --baseline "$ROOT/pilot_10000/mapping/rna/L18" \
    --out "$ROOT/pilot_10000/adaptive_t24"
```

A PASS requires identical all-hits and best-hit classifications, minimum mismatch counts, and unique oriented coordinates at all thresholds versus the independent pilot. It also verifies reference/executable/read hashes. The production runner requires a PASS with matching mapper settings, including threads. Full input must be prepared with --size 1000000. Pass --require-pilot instead of --baseline, omit --arm and --length to process all groups, and choose a new --out. Batches are at most 25,000 unique sequences, processed sequentially; batches and raw outputs are retained. Incomplete runs do not produce run_summary.json; use --resume as described below. GNU time measures mapper RSS; stop subsequent runs if mapper RSS exceeds the advisory budget (64 GiB). An optional Linux RLIMIT_AS of 80 GiB limits virtual address space of each mapper/time process, not total system memory. A pilot on one group does not prove invariance for every input or hit-cap completeness. Production is classification-only and must not be described as retaining all loci.


## Resume a failed full run

Use the same command, settings, input and output directory with `--resume`. Do not run two processes against the same output directory. The runner checks the original manifest, completed batch summaries, classification coverage and counts, saved stage sequences, and successful mapper execution records/output sizes. Previously validated raw alignments are not parsed again. Completed groups and batches are retained. An incomplete batch is moved into `_incomplete/` and rerun from k=0; no previous results are deleted. A damaged or inconsistent completed batch blocks resume. The final summary includes the number of reused batches and summed batch wall time; wall_seconds measures the current invocation only.

A singleton query is sent to RazerS as FASTA rather than FASTQ, after an observed SeqAn FASTQ parsing failure on an apparently valid one-record input (GRID-seq RNA L18 batch 8, k=3). This is a targeted workaround, not proof of the underlying parser defect. All stage FASTQs are retained for provenance; the mapper command and query_format record the actual format. Mapping settings and the independent mismatch/coordinate checks are unchanged. FASTA contains exactly the same ID and sequence; no artificial second read is added.


## Restore original reads and contacts (full-input runs)

After a PASS full mapping, run restore_contacts.py with --datasets, --dataset, --input (prepared full input), --mapping (completed adaptive directory), and --out (new directory). No new mapping is performed. It checks all completed batch classifications and saved stage inputs/execution metadata, reconciles group totals, and verifies every link against the original paired FASTQs (IDs, sequences, order and pair digest). Raw alignments are not independently re-normalized. Only full-input runs are supported.

Outputs:
- sequences.tsv.gz: one row per distinct sequence, multiplicity, eight statuses, final minimum mismatch count and best-unique oriented locus (0-based half-open coordinates, only present if unique at k=3; applicable at thresholds marked Unique).
- contacts.tsv.gz: one row per original pair, original read IDs, sequence IDs, lengths, final minimum mismatch counts and eight statuses per arm; coordinates accessible via sequence IDs.
- arm_stats.tsv: all three statuses by arm, length (including ALL), threshold and definition, separately for distinct sequences and original reads.
- contact_status_stats.tsv: all nine joint status combinations for each of 16 RNA/DNA threshold pairs and four definition pairs.
- contact_unique_matrix.tsv: both-arms-unique counts and percentages, denominator all original contacts.
- summary.json: PASS only on completion; weighted read totals and all four 4x4 both-unique count matrices (rows RNA k, columns DNA k).

An interrupted/failed output has no PASS summary and should not be used; rerun into a new directory. The classifications are ungapped Hamming-model results, not verified biological origins. The 100-hit cap and pilot validation limitations still apply.
