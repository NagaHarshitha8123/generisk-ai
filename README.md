# GeneRisk AI

GeneRisk AI is an educational Streamlit app for exploring human genetic variants, explaining machine learning predictions, and modeling Mendelian inheritance with synthetic patient records.

## Features

| Page | What you can do |
| --- | --- |
| Dashboard | View workspace activity, recent analyses, training dataset composition, and model benchmarks. |
| Genetic Explorer & ML Analysis | Search by variant rsID or gene symbol, try built-in examples, review source-specific annotations and interactive charts, and export results as CSV or JSON. The ML tab shows a predicted variant class, model probability, and feature contributions when analysis is available. |
| Patient Profile | Create, view, update, delete, and select synthetic patient records. |
| Family History | Record relatives, conditions, and known genotypes or carrier status. View an interactive pedigree-style chart. |
| Inheritance Calculator | Explore autosomal dominant, autosomal recessive, X-linked dominant, and X-linked recessive inheritance with Punnett squares and conditional offspring probabilities. |
| Genetic Risk Interpretation | Review variant evidence, ML output, family history, known zygosity, and conditional inheritance results. Save an educational interpretation to history. |
| Reports | Preview and download PDF reports for synthetic patients and filter the report history by title. |
| Analysis History | Review saved interpretations and related analysis details. |
| Model Information | Review the selected model, training and test split, benchmark results, confusion matrix, and global feature importance. |
| About & Help | Find project background, data sources, attribution, and usage guidance. |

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

## Data sources and model

- **FAVOR** supplies functional annotations and scores such as CADD, PolyPhen-2, and SIFT.
- **MyVariant.info** supplies ClinVar annotations and reported disease associations when available.
- **Ensembl REST** supplies genomic coordinates, variant consequences, and population data.
- The included classifier uses ClinVar-labeled variants. Its evaluation metrics measure performance on a benchmark dataset. The app is for educational research and demonstration with synthetic patient records.

See the [demo walkthrough](DEMO_GUIDE.md), [dataset notes](data/DATASET_README.md), and [test report](FINAL_TEST_REPORT.md).

## Attribution

GeneRisk AI extends the original [Genetic Data Explorer](https://github.com/dingonewen/genetic_data_explorer). See [attribution and licensing notes](ATTRIBUTION.md).
