# Mapper parameters screen tool

Scripts for parameter screening of RNA–chromatin contact aligners and validation of exhaustive mapping.

- [Development and scientific invariants](AGENTS.md)
- [Roadmap and current state](ROADMAP.md)
- [Current scientific methodology](METHODS.md)
- [Completed validation and pilot results](VALIDATION.md)
- [Main study](nf_rnachrom_mapping_study.ipynb) (section 1, input and environment audit)
- [Mapping and BAM name sorting](side_quests/mapper_bam_sorting/benchmark_report.ipynb) · [Technical report](side_quests/mapper_bam_sorting/REPORT.md) · [Measurements for 72 runs](side_quests/mapper_bam_sorting/measurements.tsv)
- [Historical GRID-seq pilot with saved outputs](side_quests/historical_gridseq_pilot/sprint01_reproduction.ipynb) · [Pilot report](side_quests/historical_gridseq_pilot/REPORT.md)
- [Exhaustive mapping: reproducible synthetic validation](exhaustive_mapping/README.md)
- [Production mapping and contact restoration](exhaustive_mapping/production/README.md)
- [Scientific report: validation](docs/research/01_all_mapper_validation.md)
- [Validation summary](docs/research/validation_summary.tsv)
- [Literature review](docs/research/02_literature_review.md)
- [GRID-seq Sus scrofa: completed exhaustive mapping experiment](docs/research/03_gridseq_all_mapper_results.md)
- [Earlier splice-aware experiment proposal](docs/research/04_splice_aware_plan.md) (historical proposal; current plan in ROADMAP.md)

The new study will start from the input reads and run independently of the historical pilot. The pilot covers Hamming-based exhaustive mapping, contact restoration and a filtered-RC benchmark for GRID-seq *Sus scrofa*. Its saved outputs document which calculations ran again and which used earlier results. The new mapper benchmark and Levenshtein and splice-aware analyses are planned. Legacy grid-search scripts are preserved pending review.

## Python environment and Jupyter kernel

Use a dedicated Conda environment for the notebooks and Python scripts. Python 3.10 supports `int.bit_count()` and avoids relying on the historical Python 3.7 kernel or an unrelated `python3` on PATH. The version constraints in [environment.yml](environment.yml) define a consistent starting environment, not a byte-for-byte lock of the historical environment.

From the repository root:

```bash
conda env create -f environment.yml
conda activate nf-rnachrom-mapping
python -m ipykernel install --user --name nf-rnachrom-mapping \
    --display-name "Python (nf-rnachrom-mapping)"
python -c 'import sys, yaml, numpy, pandas, matplotlib, ipykernel; print(sys.executable); print(sys.version); print(yaml.__version__, numpy.__version__, pandas.__version__, matplotlib.__version__, ipykernel.__version__)'
python -m unittest discover -s exhaustive_mapping/tests -v
python -m unittest discover -s exhaustive_mapping/production/tests -v
python -m unittest discover -s side_quests/mapper_bam_sorting -v
```

## Main study — input audit

Open [nf_rnachrom_mapping_study.ipynb](nf_rnachrom_mapping_study.ipynb) in the repository root with the `Python (nf-rnachrom-mapping)` kernel. Run section 1 on the server with the configured FASTQs, FASTA and RazerS 3 binary. The notebook runs the two exhaustive-mapping test suites, reads the input files and writes `input_audit.json` and `SHA256SUMS` to a new directory under `<results_root>/ATA/GRID-seq_Sus_scrofa/mapping_study/audit/`. It does not sample or map reads.

Check `study.preparation_status` in the report. The current reader pairs records in order, so reordered SRA spot numbers block preparation even when the ID sets agree. The GTF is optional for this section.

## Sprint 2. DNA input size and name sorting

The [notebook](side_quests/mapper_bam_sorting/benchmark_report.ipynb) and [CLI](side_quests/mapper_bam_sorting/benchmark.py) share one [configuration](side_quests/mapper_bam_sorting/config.yaml) and [experiment plan](side_quests/mapper_bam_sorting/REPORT.md). For GRID-seq DNA we compare BWA-MEM streaming directly to sort with writing an intermediate BAM before sorting. Six input sizes, two routes, three thread settings and two buffers give 72 sequential runs. Each run includes a separate BAM check. Both samtools and HTSlib must be 1.25.

**Inspect the completed series.** Select the `Python (nf-rnachrom-mapping)` kernel, keep section 3 at `mode = "view"`, and use **Run All** on the server with the saved results. To reproduce from scratch, execute sections 1–4 with `mode = "pilot"`, review the 12 runs on 1M, then set `"all"` and run the full notebook. Section 13 requires all 72 successful runs. The `"view"` mode inspects saved results without launching mapping or re-reading BAM files. Keep the 1.11 archive in place. Its six FASTQs are reused after verification. The new results go to `dna_k17_samtools_1.25_v1`. Intermediate and final BAMs are retained.

The equivalent terminal commands use Linux, GNU sort, GNU time and the BWA executable specified in the configuration. Paths for 1M and the reference come from [datasets.yaml](configs/datasets.yaml).

```bash
cd side_quests/mapper_bam_sorting
python benchmark.py plan --size 1M
python benchmark.py run --size 1M
python benchmark.py status
```

Run `status` from a second terminal if the notebook is busy. Check `progress.log` under `results_root`. A restart verifies completed files and saves unfinished attempts under `interrupted/`. After the pilot review, `python benchmark.py run` completes the remaining runs. Use `--repeat 1` for a separate replicate. To rebuild samples from scratch, configure a fresh output directory and `archive: null`, then run `python benchmark.py prepare` before the pilot. The [archived workflow](https://github.com/ryabykh2018/mapper_parameters_screen_tool/blob/4c2c59032e2c9a3946c1cc78453ba4618446c7e9/side_quests/mapper_bam_sorting/benchmark.ipynb) remains available in Git.

The [first series](https://github.com/ryabykh2018/mapper_parameters_screen_tool/blob/773828fc9b1766f50e5cfe05a3d62d9758c541d5/side_quests/mapper_bam_sorting/benchmark.ipynb) used 999,931 reads per arm. Direct streaming with `-@ 4 -m 256M` and standard compression had the shortest elapsed time in all ten final comparisons. The [55 historical measurements](https://github.com/ryabykh2018/mapper_parameters_screen_tool/blob/f368b059024276dbf5cdc9703ebc727d90c74c53/side_quests/mapper_bam_sorting/measurements.tsv) and [limitations for Nextflow](https://github.com/ryabykh2018/mapper_parameters_screen_tool/blob/f368b059024276dbf5cdc9703ebc727d90c74c53/side_quests/mapper_bam_sorting/REPORT.md#cpu-и-nextflow) remain available in Git history. The [final series](side_quests/mapper_bam_sorting/REPORT.md) uses its own output directory and recommends Pipe with `-@ 2 -m 256M` for the studied DNA k17 configuration.

## Environment maintenance

For the new DNA k17 grid use samtools 1.25 and HTSlib 1.25. Finish any active mapping or validation before updating. For an existing environment, review the transaction before confirming.

```bash
conda install -n nf-rnachrom-mapping --override-channels -c conda-forge -c bioconda --strict-channel-priority 'samtools==1.25' 'htslib==1.25'
conda activate nf-rnachrom-mapping
command -v samtools
samtools --version | head -n 2
```

Check the same executable and both versions in the notebook kernel. Keep the 1.11 series in its original directory.

To record the exact solved packages, save `conda list --explicit -n nf-rnachrom-mapping` alongside the run outputs, outside Git.

External aligners (RazerS 3, mrsFAST-Ultra, STAR, HISAT2, BWA and Bowtie2), reference genomes and historical results are not installed by this environment. Keep their existing validated binaries and paths. See the exhaustive mapping READMEs and dataset configurations. GNU `/usr/bin/time` is needed for mapping runs. The dedicated kernel was successfully used on the server (Python 3.10.22). The [pilot report](side_quests/historical_gridseq_pilot/REPORT.md) lists the versions and checks performed.
