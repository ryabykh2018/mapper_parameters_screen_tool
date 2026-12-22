# Mapper parameters screen tool

Scripts for parameter screening of RNA–chromatin contact aligners and validation of exhaustive mapping.

- [Development and scientific invariants](AGENTS.md)
- [Roadmap and current state](ROADMAP.md)
- [Current scientific methodology](METHODS.md)
- [Completed validation and pilot results](VALIDATION.md)
- [Main study](nf_rnachrom_mapping_study.ipynb) (empty notebook for the new analysis)
- [Mapping and BAM name sorting](side_quests/mapper_bam_sorting/benchmark.ipynb) · [Technical report](side_quests/mapper_bam_sorting/REPORT.md)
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

Select **Python (nf-rnachrom-mapping)** in the existing JupyterLab server. For sprint 2, after the technical checks are recorded in the [report](side_quests/mapper_bam_sorting/REPORT.md), open [benchmark.ipynb](side_quests/mapper_bam_sorting/benchmark.ipynb) in the Git checkout and run its code cells in order. They check paths, run the four-way timed BWA-MEM comparison, and display the results. The 100,000-read DNA pilot completed successfully according to the researcher. All six arm/config combinations (999,931 reads per arm, four schemes each) passed. The notebook defaults to analysis of the saved full batch (run_mapping = False), excluding the default BWA configuration from plots. All eight samtools sort settings in section 8 passed on DNA/k11. All 12 comparisons in section 9 passed, including six new runs on DNA/k17, RNA/k17 and RNA/k11 with `-@ 0` and `-@ 4`, `-m 256M` and standard compression. Keep `run_mapping = False`, `run_sort_benchmark = False` and `run_confirmation = False` to analyze saved results only. Section 9 reuses the four original pipelines and both selected DNA/k11 runs, checks record equivalence within each group, and reports changes relative to the original pipeline with samtools view. Set run_mapping = True only for an intentional new four-scheme batch. For a small pilot, set n_reads to 100000 or less. The archived notebook can be viewed without running it.

For the HISAT2, Bowtie2 and STAR comparison, run section 1 and then section 10. Check [mappers.yaml](side_quests/mapper_bam_sorting/mappers.yaml) for the server paths. Set `run_other_mappers = True` to run the 18 measurements. The script checks the HISAT2 index version and its chromosome sequences against the canonical FASTA before mapping. The default `False` only reads saved results. Section 10 requires no prior BWA-MEM results.

To update the environment after a YAML change, run `conda env update -n nf-rnachrom-mapping -f environment.yml --prune`. To record the exact solved packages, save `conda list --explicit -n nf-rnachrom-mapping` alongside the run outputs, outside Git.

External aligners (RazerS 3, mrsFAST-Ultra, STAR, HISAT2, BWA and Bowtie2), reference genomes and historical results are not installed by this environment. Keep their existing validated binaries and paths. See the exhaustive mapping READMEs and dataset configurations. GNU `/usr/bin/time` is needed for mapping runs. The dedicated kernel was successfully used on the server (Python 3.10.22). The [pilot report](side_quests/historical_gridseq_pilot/REPORT.md) lists the versions and checks performed.
