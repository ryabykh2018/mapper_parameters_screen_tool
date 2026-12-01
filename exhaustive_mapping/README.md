# Exhaustive mapping — validation oracle (initial prototype)

Independent small-reference Hamming-distance ground truth for validating all-mappers. Not intended for whole-genome production mapping. Python 3.8+, standard library only. Run commands from `exhaustive_mapping/`. Use a separate work directory outside the Git repository.

```bash
WORK=/mnt/scratch/rnachrom/ryabykh2018/mapping_study/results/validation/oracle_smoke
python -m unittest discover -s tests -v
python validation/generate_test_data.py --out-dir "$WORK/input" --reads-per-length 12
for L in $(seq 12 27); do
  python validation/brute_force_mapping.py \
    --reference "$WORK/input/reference.fa" \
    --reads "$WORK/input/reads_${L}.fastq" \
    --max-mismatches 2 --out-dir "$WORK/oracle/L${L}"
done
```

For the main validation fixture, use `--reads-per-length 100` (default) and a fresh work directory. All output files are created exclusively (no silent overwrites). Input FASTQ files must have four lines per record. FASTA is multiline. Duplicate IDs, empty sequences and symbols outside ACGTN are rejected. The optional `--with-n-spacers` creates a separate technical fixture for ambiguous reference bases; the oracle accepts ACGTN references and reads. A position is a match only when both bases are identical A/C/G/T; N-N is a mismatch. Use --with-n-reads to append N-containing control reads. Generation labels are not ground truth: random background matches can change each read's status, especially for short reads. Inspect `status.tsv` to check coverage of Unmapped/Unique/Multi cases before formal validation.

`hits.tsv`: read_id, chr, start, end, strand, mismatches. Coordinates are zero-based half-open; both strands count separately (including palindromes). All hits are returned, with no cap or clipping, indels or splicing. Contig boundaries are respected. `status.tsv` includes every input ID at each threshold, with all-hits/best-hit counts and statuses. A missing `min_mismatches` means no permissible hit at that threshold. The generator writes one FASTQ per read length, a manifest and generation-case labels.

Next: implement independent SAM normalization/comparison, record all-mapper versions and commands, compare every oriented locus and mismatch count at each supported threshold. Reject missing and unexpected hits. Validate mrsFAST-Ultra and RazerS 3 against the same oracle. The upstream mrsFAST-Ultra source restricts window size to 8–14 and reduces the requested mismatch threshold when read_length/window_size - 1 is smaller; therefore do not assume full sensitivity at k=2 for lengths below 24. This is a necessary seed-size condition, not empirical validation.
