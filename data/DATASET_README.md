# GeneRisk AI v2 datasets

The draft classifiers use public MyVariant.info annotations joined to ClinVar. The CSVs contain human variant annotations and no patient records. Generated dataset CSVs are excluded from Git.

- `training_variants_v2.csv` contains development data for training, calibration, and internal gene-disjoint testing.
- `benchmark_variants_v2.csv` contains a separately queried cohort of ten genes. Its variant identifiers and genes are checked for overlap with development.
- Acquisition uses the MyVariant GRCh37 genomic allele key, ClinVar allele IDs and, where present, dbSNP identifiers. It requires a reviewed assertion, agreement among informative binary labels, and stable allele identifiers.
- gnomAD overall alternate-allele frequency comes from `gnomad_exome.af.af` or, when unavailable, `gnomad_genome.af.af`. Missing frequencies remain missing until training-only imputation.
- Computational scores come from CADD and dbNSFP. Strong benchmark agreement can reflect input availability, sampling, and shared evidence between upstream predictors and ClinVar labels.

Run `python -m scripts.prepare_dataset` to query both cohorts. See the [validation report](../MODEL_VALIDATION_REPORT.md) for exact counts and results and the [attribution notes](../ATTRIBUTION.md) for provider terms.
