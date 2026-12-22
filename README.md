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

Sprint 2 is complete. For 999,931 reads per arm, streaming directly to `samtools sort -n -@ 4 -m 256M -T ./sort_tmp -o sorted.bam -` with standard compression gave the shortest elapsed time in all ten final three-way comparisons. Alignment records and their multiplicities matched within each group. BWA-MEM, HISAT2 and Bowtie2 stream SAM. STAR streams unsorted BAM. See the [technical report](side_quests/mapper_bam_sorting/REPORT.md) for resource trade-offs and the limits of the Nextflow recommendation.

Select **Python (nf-rnachrom-mapping)** on the server and open [benchmark.ipynb](side_quests/mapper_bam_sorting/benchmark.ipynb). Keep `run_mapping`, `run_sort_benchmark`, `run_confirmation` and `run_other_mappers` set to `False` to read saved results. Sections 1–9 cover BWA-MEM. Sections 8 and 9 use the full `batch_dir` selected in sections 1–2. A new full batch stores follow-up results inside its own directory. For a technical pilot set `n_reads = 100000`, enable only `run_mapping` and stop after section 7.

For the HISAT2, Bowtie2 and STAR comparison, run section 1 and then section 10. Check [mappers.yaml](side_quests/mapper_bam_sorting/mappers.yaml) for the server paths. Set `run_other_mappers = True` to run the 18 measurements. The script checks the HISAT2 index version and its chromosome sequences against the canonical FASTA before mapping. The default `False` only reads saved results. Section 10 requires no prior BWA-MEM results.

To update the environment after a YAML change, run `conda env update -n nf-rnachrom-mapping -f environment.yml --prune`. To record the exact solved packages, save `conda list --explicit -n nf-rnachrom-mapping` alongside the run outputs, outside Git.

External aligners (RazerS 3, mrsFAST-Ultra, STAR, HISAT2, BWA and Bowtie2), reference genomes and historical results are not installed by this environment. Keep their existing validated binaries and paths. See the exhaustive mapping READMEs and dataset configurations. GNU `/usr/bin/time` is needed for mapping runs. The dedicated kernel was successfully used on the server (Python 3.10.22). The [pilot report](side_quests/historical_gridseq_pilot/REPORT.md) lists the versions and checks performed.
