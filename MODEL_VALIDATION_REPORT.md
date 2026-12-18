# GeneRisk AI v2 model validation

**Run date** 17 December 2026 · **Selected model** logistic regression · **Seed** 42

These are measurements from the bundled v2 artifacts. The classification task is agreement with sampled ClinVar labels for human variants. The model does not estimate personal disease risk.

## Data quality and allele frequency

- MyVariant.info serves overall alternate-allele frequency at `gnomad_exome.af.af` and `gnomad_genome.af.af`. Training and inference use exomes first, then genomes. The previous query used a different dbNSFP path and the old training file had no observed frequencies. A missing value stays missing until train-fitted median imputation. An observed zero stays zero. The exome and genome sources may differ in coverage and sample composition.
- For each predeclared gene, acquisition requested up to 120 hits per benign or pathogenic search. Usable labels had at least one assertion with review criteria and agreement among informative condition-level assertions. The cohort excludes uncertain, conflicting, mixed, and unsupported labels, drops records without stable allele identifiers, and excludes conflicting or cross-gene identifiers. MyVariant genomic keys are GRCh37.
- Acquisition retained 4,808 development records and 2,284 separately queried benchmark records. After excluding records with no usable numerical input, 3,545 development and 1,866 benchmark records were evaluated or used for development. Measured frequency coverage was **1,865/3,545 (52.6%)** in development and **1,135/1,866 (60.8%)** in the benchmark.
- Missingness was strongly class-dependent in development. Frequency was observed for **1,553/2,321 (66.9%)** benign-class variants and **312/1,224 (25.5%)** pathogenic-class variants. Annotation coverage and database ascertainment can influence model performance and which variants receive a prediction.

## Leakage controls and evaluation

Training (2,056 variants, 13 genes), calibration (689 variants, 4 genes), and the internal test (800 variants, 6 genes) used distinct genes. Candidate selection used gene-grouped cross-validation inside training only. Preprocessing was fit within training folds. The separate benchmark used ten predeclared genes queried independently of development. Both cohorts were checked for overlap by gene, MyVariant allele key, ClinVar allele ID, and dbSNP rsID. Zero rows were removed by the final cross-cohort overlap filter. ClinVar supplied labels for both benchmarks.

| Calibrated model, threshold 0.50 | Accuracy | Precision | Recall | F1 | ROC-AUC | Brier score |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Internal gene holdout | 0.9575 | 0.9681 | 0.9033 | 0.9346 | 0.9911 | 0.03124 |
| Separately queried ClinVar genes | 0.9486 | 0.9233 | 0.9440 | 0.9335 | 0.9866 | 0.04015 |

Confusion matrices use rows for true class and columns for predicted class, with benign first. Internal `[[523, 8], [26, 243]]`. Separate ClinVar benchmark `[[1096, 56], [40, 674]]`.

Sigmoid calibration used only the calibration genes. On the internal holdout the Brier score changed from **0.03029 to 0.03124**, and on the separately queried benchmark from **0.03952 to 0.04015**. ROC-AUC was unchanged at the displayed precision. The calibration step is implemented and evaluated, but it did not improve Brier score on these cohorts. Class probabilities are sensitive to the curated cohort's sampling and class prevalence.

## Predictor–label circularity

| Same-family ablation | Internal ROC-AUC | Separate ClinVar ROC-AUC |
| --- | ---: | ---: |
| All features | 0.9911 | 0.9866 |
| Without CADD, PolyPhen-2, and SIFT | 0.9869 | 0.9798 |
| Without population frequency | 0.9914 | 0.9860 |

Removing the in-silico scores reduced ROC-AUC modestly. Remaining consequence and frequency features can encode curation and ascertainment, and the comparison cannot isolate circularity. Gene-level isolation prevents direct gene reuse by this classifier. It cannot establish whether upstream predictor development used related variants or whether ClinVar submitters consulted these scores. The results also cannot be compared directly with the older model because cohort inclusion and partitioning changed. [Grimm et al. on two types of circularity](https://onlinelibrary.wiley.com/doi/10.1002/humu.22768)

## Independent functional comparison

The frozen model was evaluated against an independently measured LMNA protein-abundance assay in ventricular cardiomyocytes. LMNA was absent from all four ClinVar partitions. The analysis matched exact GRCh38 single-nucleotide alleles and averaged predictions when multiple matched alleles produced the same protein substitution. No ClinVar classification was used to select the subset or as the assay outcome.

Predicted pathogenic-class probability had **Spearman ρ = 0.289** with experimentally measured loss of protein abundance across **3,683 substitutions** from **4,095 allele-to-substitution matches**. This is exploratory functional concordance on one gene and one measured mechanism. Unmapped substitutions and variants without usable inputs were excluded. Clinical discrimination and calibration remain unvalidated against an independently labeled clinical cohort. [MaveDB score set](https://www.mavedb.org/score-sets/urn:mavedb:00001333-a-1), [Measured assay results](models/functional_validation.json)

## Explainability and reproducibility

Local plots use exact interventional SHAP on calibrated probability. For six features, all 64 coalitions are evaluated against 16 training reference rows. The baseline plus the feature contributions reconstructs the prediction. Global importance averages absolute SHAP values across 48 training examples. These associations depend on the background population and may include biologically implausible feature combinations when correlated inputs are intervened on independently.

Run from the repository root with the Python environment active.

```powershell
python -m scripts.prepare_dataset
python -m scripts.train_model
python -m scripts.validate_functional
python -m pytest -q
```

The acquisition commands create local CSVs, which remain ignored by Git. The hashes in [model metadata](models/model_metadata.json) identify the exact inputs used in this run. Public API records, coverage and ordering can change. [Evaluation metrics](models/evaluation_metrics.json) contain the curves, confusion matrices, feature ablations and split membership displayed in **Model Information**. [MyVariant.info data sources](https://docs.myvariant.info/en/latest/doc/data_source.html)

The final Windows run passed all 39 tests. The suite verifies SHAP additivity, gene separation, and rendering of the benchmark and functional results.
