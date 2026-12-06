# Training Dataset Documentation (`data/training_variants.csv`)

## Source & Acquisition
- **API Source**: MyVariant.info (`https://myvariant.info/v1/query`), aggregating:
  - **ClinVar** (`clinvar.rcv.clinical_significance`) for binary ground-truth labels
  - **CADD** (`cadd.phred`, `cadd.consequence`, `cadd.gene.genename`)
  - **dbNSFP** (`polyphen2.hdiv.score`, `polyphen2.hvar.score`, `sift.score`, `gnomad_exomes.af`)
  - **dbSNP** (`dbsnp.rsid`)
- **Acquisition Script**: `scripts/prepare_dataset.py`
- **Download Date**: `2026-12-06`
- **Genome Assembly**: `GRCh38`
- **Usage Conditions**: Publicly accessible academic/research APIs; no authentication required.

## Dataset Size & Class Distribution
- **Total Unique Variants**: `1,800`
- **Class `1` (Pathogenic / Likely pathogenic)**: `863`
- **Class `0` (Benign / Likely benign)**: `937`

## Cleaning & Filtering Methodology
1. Excluded Uncertain Significance (VUS), Conflicting Interpretations, Risk Factor, and Drug Response entries.
2. Preserved `variant_id`, `gene`, `ref`, `alt`, and `genome_assembly`.
3. Deduplicated by `variant_id`.
4. Left missing computational scores as `NaN` (imputed inside the training pipeline only).
5. Excluded `clinical_significance` and disease names from model input features.

## Methodological Limitation: Predictor–Label Circularity
Pre-computed in-silico predictors (CADD, PolyPhen2, SIFT) are themselves trained on or calibrated against curated variant databases that overlap with ClinVar. Consequently, model evaluation metrics reflect agreement with ClinVar-annotated computational features rather than independent clinical validation.
