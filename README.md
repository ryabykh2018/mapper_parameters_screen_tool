# Mapper parameters screen tool

Scripts for parameter screening of RNA–chromatin contact aligners and validation of exhaustive mapping.

- [Development and scientific invariants](AGENTS.md)
- [Roadmap and current state](ROADMAP.md)
- [Current scientific methodology](METHODS.md)
- [Completed validation and pilot results](VALIDATION.md)
- [Unified research notebook](nf_rnachrom_mapping_study.ipynb) (sprint 1 reference, executed on server; see VALIDATION.md)
- [Exhaustive mapping: reproducible synthetic validation](exhaustive_mapping/README.md)
- [Production mapping and contact restoration](exhaustive_mapping/production/README.md)
- [Scientific report: validation](docs/research/01_all_mapper_validation.md)
- [Validation summary](docs/research/validation_summary.tsv)
- [Literature review](docs/research/02_literature_review.md)
- [GRID-seq Sus scrofa: completed exhaustive mapping experiment](docs/research/03_gridseq_all_mapper_results.md)
- [Earlier splice-aware experiment proposal](docs/research/04_splice_aware_plan.md) (historical proposal; current plan in ROADMAP.md)

The Hamming-model GRID-seq Sus scrofa exhaustive mapping and contact restoration are complete. A filtered-RC pilot benchmark was completed on the server; its code and executed notebook are recorded in sprint 1; cached historical results were checked and derived summary tables reproduced. The restored-contact tables and decompressed sequence/contact files passed regression on 16 December 2026 (see VALIDATION.md). The full main-mapper benchmark and Levenshtein/splice-aware investigations are planned, not completed. Legacy grid-search scripts are preserved pending a dependency and reproducibility audit.

## Python environment and Jupyter kernel

Use a dedicated Conda environment for the unified notebook and Python scripts. Python 3.10 supports `int.bit_count()` and avoids relying on the historical Python 3.7 kernel or an unrelated `python3` on PATH. The version constraints in [environment.yml](environment.yml) define a consistent starting environment, not a byte-for-byte lock of the historical environment.

From the repository root:

```bash
conda env create -f environment.yml
conda activate nf-rnachrom-mapping
python -m ipykernel install --user --name nf-rnachrom-mapping \
    --display-name "Python (nf-rnachrom-mapping)"
python -c 'import sys, yaml, numpy, pandas, matplotlib, ipykernel; print(sys.executable); print(sys.version); print(yaml.__version__, numpy.__version__, pandas.__version__, matplotlib.__version__, ipykernel.__version__)'
python -m unittest discover -s exhaustive_mapping/tests -v
python -m unittest discover -s exhaustive_mapping/production/tests -v
```

In the existing JupyterLab server, open `nf_rnachrom_mapping_study.ipynb` from the repository root and select **Python (nf-rnachrom-mapping)**. Restart the kernel and run all cells to start a new reproduction directory; for a single existing-run check, keep the current kernel and execute only the relevant check. The notebook uses `sys.executable` for its Python subprocesses. A separate JupyterLab installation is not needed. To update the environment after a change to the YAML, run `conda env update -n nf-rnachrom-mapping -f environment.yml --prune`. To record the exact solved packages, save `conda list --explicit -n nf-rnachrom-mapping` alongside the run outputs, outside Git.

External aligners (RazerS 3, mrsFAST-Ultra, STAR, HISAT2, BWA and Bowtie2), reference genomes and historical results are not installed by this environment. Keep their existing validated binaries and paths. See the exhaustive mapping READMEs and dataset configurations. GNU `/usr/bin/time` is needed for mapping runs. The dedicated kernel was successfully used on the server (Python 3.10.22). The exact versions and scope of regression are recorded in VALIDATION.md.
