# Attribution and licensing

## Original project

GeneRisk AI extends **Genetic Data Explorer** by dingonewen. Upstream (Genetic Data Explorer by dingonewen) is MIT-licensed; attribution preserved in LICENSE and ATTRIBUTION.md. Third-party data (ClinVar, gnomAD, etc.) remains subject to its own terms. [Original repository](https://github.com/dingonewen/genetic_data_explorer/)

## Data and model provenance

| Source | Use and terms to review |
| --- | --- |
| FAVOR / GenoHub | Functional annotations and precomputed scores. Verify terms for the bundled sample responses and upstream scores before republishing them. [FAVOR documentation](https://docs.genohub.org/) |
| MyVariant.info and ClinVar | Variant annotations, clinical significance, and training labels. MyVariant.info aggregates data from multiple providers. Review the terms for the individual fields used. [MyVariant.info data sources](https://docs.myvariant.info/en/latest/doc/data_source.html), [ClinVar maintenance and use](https://www.ncbi.nlm.nih.gov/clinvar/docs/maintenance_use/) |
| CADD and dbNSFP | Source predictors used during training. CADD and dbNSFP have use restrictions on some distributions. The terms applicable to redistribution of the bundled model and fixtures require confirmation with the relevant providers. [CADD downloads](https://cadd.gs.washington.edu/download), [dbNSFP licensing](https://www.dbnsfp.org/license/) |
| Ensembl | Coordinates, consequences, and population annotations. Review the source and release terms for third-party fields. [Ensembl terms](https://useast.ensembl.org/info/about/legal/disclaimer.html) |
| GTEx | Bundled mock response. Confirm the original source and terms for that fixture before redistribution. [GTEx Portal](https://gtexportal.org/home/) |
| MaveDB | External functional comparison uses the LMNA protein-abundance score set. The repository stores aggregate validation results. [Score set](https://www.mavedb.org/score-sets/urn:mavedb:00001333-a-1) |

See [training dataset notes](data/DATASET_README.md) for the data acquisition and preprocessing sources. The application loads a bundled joblib model, so operators should use model files from a trusted checkout or their own training run.

## Software dependencies

Package metadata identifies Streamlit and Requests as Apache-2.0, scikit-learn, joblib, pandas, and NumPy as BSD-3-Clause, Plotly as MIT, and fpdf2 as LGPL-3.0-only. pytest is a development dependency under MIT. Third-party packages are installed separately from the project source. Keep the notices and license files shipped with their distributions when redistributing an image. [fpdf2 package metadata](https://pypi.org/project/fpdf2/)

GeneRisk AI is an educational research prototype using synthetic patient and family records.
