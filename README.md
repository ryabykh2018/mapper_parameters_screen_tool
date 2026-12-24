# Mapper parameters screen tool

Scripts for parameter screening of RNA–chromatin contact aligners and validation of exhaustive mapping.

- [Development and scientific invariants](AGENTS.md)
- [Roadmap and current state](ROADMAP.md)
- [Current scientific methodology](METHODS.md)
- [Completed validation and pilot results](VALIDATION.md)
- [Main study](nf_rnachrom_mapping_study.ipynb) (empty notebook for the new analysis)
- [Mapping and BAM name sorting](side_quests/mapper_bam_sorting/benchmark.ipynb) · [Technical report](side_quests/mapper_bam_sorting/REPORT.md) · [Measurements for 55 runs](side_quests/mapper_bam_sorting/measurements.tsv)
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

## Sprint 2. DNA input size and name sorting

The current [notebook](side_quests/mapper_bam_sorting/benchmark.ipynb) compares BWA-MEM `-k 17` with three ways of sending DNA alignments to `samtools sort -n`. The [experiment plan](side_quests/mapper_bam_sorting/REPORT.md#масштабирование-dna-k17) covers six nested inputs from 999,931 to 53,136,063 reads. Check [scaling.yaml](side_quests/mapper_bam_sorting/scaling.yaml) and [datasets.yaml](configs/datasets.yaml) before running on the server. The script uses Linux, GNU sort, GNU time, BWA and samtools.

**Existing DNA k17 series.** Select the `Python (nf-rnachrom-mapping)` kernel and use **Run All**. Section 7.1 has `run_full_256 = True` by default. If the full input already has a verified `pipe / 768M / default` result and no `pipe / 256M / default` result, this starts one full-input run and checks its BAM. Set `run_full_256 = False` in the first cell for read-only use. The other launch switches are off. After completion, Run All reads the saved results.

**Starting from scratch**

1. In section 2 set `prepare_samples = True` once to build and verify the samples. The original two FASTQs remain in place.
2. In section 4 set `run_stage_1 = True` and `only_size = "1M"` for the first three runs. Check the results and free disk space. Set `only_size = None` to complete stage I. Intermediate files are retained.
3. Choose the route and sorting parameters in sections 5–7 as the results become available. Leave run switches off when reading saved results.

The following commands run preparation and stage I from the repository root. Omit `--run` to print the plan. Completed runs are verified before reuse.

```bash
python side_quests/mapper_bam_sorting/run_dna_scaling.py prepare --run
python side_quests/mapper_bam_sorting/run_dna_scaling.py 1 --size 1M --run
python side_quests/mapper_bam_sorting/run_dna_scaling.py 1 --run
```

The [first series](https://github.com/ryabykh2018/mapper_parameters_screen_tool/blob/773828fc9b1766f50e5cfe05a3d62d9758c541d5/side_quests/mapper_bam_sorting/benchmark.ipynb) used 999,931 reads per arm. Direct streaming with `-@ 4 -m 256M` and standard compression had the shortest elapsed time in all ten final comparisons. The [55 measurements](side_quests/mapper_bam_sorting/measurements.tsv) and [limitations for Nextflow](side_quests/mapper_bam_sorting/REPORT.md#cpu-и-nextflow) remain available. The new series uses its own output directory.

## Environment maintenance

For the new DNA k17 grid use samtools 1.25 and HTSlib 1.25. Finish any active mapping or validation before updating. For an existing environment, review the transaction before confirming.

```bash
conda install -n nf-rnachrom-mapping --override-channels -c conda-forge -c bioconda --strict-channel-priority 'samtools==1.25' 'htslib==1.25'
conda activate nf-rnachrom-mapping
command -v samtools
samtools --version | head -n 2
```

Check the same executable and both versions in the notebook kernel. Keep the 1.11 series in its original directory. Use `run_full_256 = False` for read-only access to the old notebook. The 1.25 grid needs a separate results directory.

To record the exact solved packages, save `conda list --explicit -n nf-rnachrom-mapping` alongside the run outputs, outside Git.

External aligners (RazerS 3, mrsFAST-Ultra, STAR, HISAT2, BWA and Bowtie2), reference genomes and historical results are not installed by this environment. Keep their existing validated binaries and paths. See the exhaustive mapping READMEs and dataset configurations. GNU `/usr/bin/time` is needed for mapping runs. The dedicated kernel was successfully used on the server (Python 3.10.22). The [pilot report](side_quests/historical_gridseq_pilot/REPORT.md) lists the versions and checks performed.
