# GeneRisk AI v2 model card

## Intended use

An educational variant-classification benchmark and synthetic research demonstration. It is designed for teaching about genomic annotation, classifier behavior, and validation. Clinical decisions, personal disease-risk estimates, and interpretation of real patient records are outside that scope.

## Model and inputs

The selected pipeline uses logistic regression and sigmoid calibration. The six model inputs are CADD PHRED, PolyPhen-2 HDIV/HVAR, SIFT, gnomAD alternate-allele frequency, and consequence. Frequency uses exomes first and genomes second, with missing values imputed from development training. SHAP shows changes in calibrated class probability relative to a sampled training background.

Model selection used gene-grouped folds. The final training set had 2,056 variants and sigmoid calibration used 689 variants from distinct genes. The artifact checksum and development cohort digests appear in [model metadata](../models/model_metadata.json).

## Measured performance

| ClinVar evaluation cohort | Variants | Accuracy | Precision | Recall | F1 | ROC-AUC |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Internal gene holdout | 800 | 0.9575 | 0.9681 | 0.9033 | 0.9346 | 0.9911 |
| Separately queried and gene-disjoint | 1,866 | 0.9486 | 0.9233 | 0.9440 | 0.9335 | 0.9866 |

On the second ClinVar cohort, the Brier score was 0.03952 before and 0.04015 after calibration. Independently measured LMNA protein-abundance loss had Spearman correlation 0.289 with model probabilities across 3,683 matched substitutions. This assay measures one functional mechanism. See the [full validation report](../MODEL_VALIDATION_REPORT.md) for split membership, ablations, and the confusion matrices.

## Limitations

ClinVar label and predictor evidence can overlap upstream even with gene-disjoint partitions. Frequency missingness differed by class during development. The sampled labels, limited genes, ancestry and assay coverage, and imputation affect generalizability. Calibration did not improve Brier scores on the two measured holdouts. Model estimates are benchmark class probabilities and are independent of the app's conditional inheritance calculations.

Upstream (Genetic Data Explorer by dingonewen) is MIT-licensed; attribution preserved in LICENSE and ATTRIBUTION.md. Third-party data (ClinVar, gnomAD, etc.) remains subject to its own terms. See [attribution](../ATTRIBUTION.md).
