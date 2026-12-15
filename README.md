# Mapper parameters screen tool

Scripts for parameter screening of RNA–chromatin contact aligners and validation of exhaustive mapping.

- [Development and scientific invariants](AGENTS.md)
- [Roadmap and current state](ROADMAP.md)
- [Current scientific methodology](METHODS.md)
- [Completed validation and pilot results](VALIDATION.md)
- [Unified research notebook](nf_rnachrom_mapping_study.ipynb) (sprint 1 reproduction; server verification pending)
- [Exhaustive mapping: reproducible synthetic validation](exhaustive_mapping/README.md)
- [Production mapping and contact restoration](exhaustive_mapping/production/README.md)
- [Scientific report: validation](docs/research/01_all_mapper_validation.md)
- [Validation summary](docs/research/validation_summary.tsv)
- [Literature review](docs/research/02_literature_review.md)
- [GRID-seq Sus scrofa: completed exhaustive mapping experiment](docs/research/03_gridseq_all_mapper_results.md)
- [Earlier splice-aware experiment proposal](docs/research/04_splice_aware_plan.md) (historical proposal; current plan in ROADMAP.md)

The Hamming-model GRID-seq Sus scrofa exhaustive mapping and contact restoration are complete. A filtered-RC pilot benchmark was completed on the server; its code, notebook and reproducibility checks are being integrated in sprint 1. The full main-mapper benchmark and Levenshtein/splice-aware investigations are planned, not completed. Legacy grid-search scripts are preserved pending a dependency and reproducibility audit.
