# GeneRisk AI

GeneRisk AI is an educational Streamlit app for exploring human genetic variants, explaining machine learning predictions, and modeling Mendelian inheritance with synthetic patient records.

Use synthetic records only. The outputs are for educational research and demonstration.

**Educational use only:** not a diagnosis, not a clinical ACMG/AMP classification.

![GeneRisk AI research dashboard on desktop](screenshots/dashboard.png)

[Chromosome map](screenshots/chromosome-map.png) · [Three-generation pedigree](screenshots/family-pedigree.png) · [PDF report workspace](screenshots/reports.png)

## Acknowledgments

GeneRisk AI is built on Genetic Data Explorer (https://github.com/dingonewen/genetic_data_explorer) by dingonewen, used under the MIT License. The single-variant search, the 3-API client (FAVOR, MyVariant.info, Ensembl) and the basic pathogenicity, frequency and consensus charts come from that project. The ML classifier, SHAP explainability, batch VCF workspace, Mendelian calculator, pedigree, patient database, PDF reports, parent-to-child risk analysis and privacy features were added by Naga Harshitha. See LICENSE.

## Features

| Page | What you can do |
| --- | --- |
| Dashboard | View workspace activity, recent analyses, training dataset composition, and model benchmarks. |
| Genetic Explorer & ML Analysis | Search by variant rsID or gene symbol, try built-in examples, review source-specific annotations and interactive charts, and export results as CSV or JSON. The ML tab shows a predicted variant class, model probability, and feature contributions when analysis is available. |
| Batch Variant Workspace | Upload a synthetic VCF or enter public rsIDs, compare variants side by side, inspect reported evidence, and explore positions on an interactive chromosome map. Model predictions have their own tab. |
| Parent-to-Child Risk | Upload two synthetic parent VCFs or load a bundled couple to see Mendelian child probabilities, Punnett squares, X-linked sex-specific results, compound-heterozygosity alerts, and a separate ML pathogenicity score. Includes consent and delete-session controls. |
| Patient Profile | Create, view, update, delete, and select synthetic patient records. |
| Family History | Record relatives and save an interactive three-generation pedigree with explicit parent links. Check compatibility of known genotypes for one synthetic autosomal variant. |
| Inheritance Calculator | Explore autosomal dominant, autosomal recessive, X-linked dominant, and X-linked recessive inheritance with Punnett squares and conditional offspring probabilities. |
| Genetic Risk Interpretation | Review variant evidence, ML output, family history, known zygosity, and conditional inheritance results. Save an educational interpretation to history. |
| Reports | Preview and download PDF reports with genetic evidence, a saved pedigree diagram, available SHAP contributions, model limitations, and clickable sources. Filter report history by title. |
| Analysis History | Review saved interpretations and related analysis details. |
| Model Information | Review the selected model, training and test split, benchmark results, confusion matrix, and global feature importance. |
| About & Help | Find project background, data sources, attribution, and usage guidance. |

## Parent-to-Child Risk Analysis

GeneRisk AI includes a **Parent-to-Child Risk** page (`src/pages_parent_child.py` + `src/parental_analysis.py`) that compares two synthetic parental VCFs (with first-sample `GT` parsing) against a curated 12-gene inheritance table (`data/gene_inheritance.json`), computes Mendelian offspring probabilities (including sex-specific X-linked breakdowns and autosomal recessive compound heterozygosity alerts), auto-fills parental genotypes in the pedigree, and exports a **Child Risk** section in PDF reports.

### Demo Steps
1. Open **Parent-to-Child Risk** from the sidebar.
2. Select a bundled synthetic couple (e.g., `HBB rs334 (Carrier x Carrier, AR)`) and click **Load demo couple** (or upload two synthetic VCFs after checking the in-memory consent box).
3. Review the Punnett square, conditional probability bar chart, 2-sentence summary, and separate ML pathogenicity score.
4. Click **Delete session data** at any time to clear uploaded/demo data from `st.session_state`.

## Run locally

Use Python 3.11, the version used by the Docker image.

```powershell
git clone https://github.com/NagaHarshitha8123/generisk-ai.git
cd generisk-ai
python -m venv venv
.\venv\Scripts\python.exe -m pip install -r requirements.txt
.\venv\Scripts\python.exe -m streamlit run app.py
```

On macOS or Linux, use `python3 -m venv venv` and replace `.\venv\Scripts\python.exe` with `./venv/bin/python`. You can also start the app with `docker compose up --build`.

Open [http://localhost:8501](http://localhost:8501).

## Try the app

1. Open **Genetic Explorer & ML Analysis** and search for `rs429358` or try an example. Live searches show which providers returned data.
2. To view bundled sample annotations, turn off **Use Real API** and search for an example rsID.
3. Open **Patient Profile**, select a synthetic patient, and explore **Family History** or the **Inheritance Calculator**.
4. Review available evidence in **Genetic Risk Interpretation** or generate a PDF from **Reports**.

The app initializes a local SQLite database for synthetic patient profiles, family records, analysis history, and report metadata.

### Batch and pedigree workflows

- Open **Batch Variant Workspace**, download its synthetic example, and upload it as a plain-text VCF. Select the file's reference assembly and confirm that its records are synthetic. Batches accept up to 20 distinct alleles or public rsIDs. Multi-allelic rows are split and sample columns are ignored. The workspace supports exact SNV lookups and can use a matching rsID for short non-SNV alleles. Symbolic and structural alleles are skipped and reported.
- Enable **Query public annotation services** in the workspace for live lookup. It checks build, position, REF, and ALT before accepting coordinate annotations. Only queried allele information or public IDs leave the app. Provider failures appear in individual rows. Lookups are cached for up to an hour.
- In **Family History**, edit the three-generation template for the active synthetic patient. Use parent IDs from the preceding generation. The compatibility check covers explicitly recorded autosomal biallelic genotypes. The separate **Inheritance Calculator** continues to show conditional probabilities.

Reference documentation covers [VCF fields](https://github.com/samtools/hts-specs/blob/master/VCFv4.3.tex), [ClinVar classifications](https://www.ncbi.nlm.nih.gov/clinvar/docs/clinsig/), and [Ensembl variation data](https://rest.ensembl.org/documentation/info/variation_id).

## Data sources and model

- **FAVOR** supplies functional annotations and scores such as CADD, PolyPhen-2, and SIFT.
- **MyVariant.info** supplies ClinVar annotations and reported disease associations when available.
- **Ensembl REST** supplies genomic coordinates, variant consequences, and population data.
- The included classifier uses ClinVar-labeled variants. Model Information shows gene-disjoint benchmark results, calibration, SHAP explanations, and functional-assay concordance. See the [v2 model validation report](MODEL_VALIDATION_REPORT.md) for measured outcomes and limitations.

See the [demo walkthrough](DEMO_GUIDE.md), [dataset notes](data/DATASET_README.md), and [test report](FINAL_TEST_REPORT.md).

## Attribution

GeneRisk AI extends the original [Genetic Data Explorer](https://github.com/dingonewen/genetic_data_explorer). See [attribution and licensing notes](ATTRIBUTION.md).

## Development checks

Install `requirements-dev.txt` and run `python -m pytest -q` using the project virtual environment. GitHub Actions runs the test suite on Linux and Windows and checks Docker startup on Linux. See the [codebase audit](AUDIT_REPORT.md) for findings and verification results.

Docker Compose binds the app to localhost and stores its SQLite database in a named volume. For local Python runs, set `GENERISK_DB_PATH` to use a different database file. Keep this app in a trusted environment and use only synthetic patient records.

To preview the isolated demo configuration locally, set `GENERISK_SESSION_DEMO=true` before starting Streamlit. This uses one in-memory database per browser session, bundled inputs, and offline annotations.

- [Architecture and data boundaries](docs/ARCHITECTURE.md)
- [Model card](docs/MODEL_CARD.md) and [measured validation results](MODEL_VALIDATION_REPORT.md)
- [Deployment instructions and licensing conditions](docs/DEPLOYMENT.md)
- [Final implementation verification](FINAL_TEST_REPORT.md)
