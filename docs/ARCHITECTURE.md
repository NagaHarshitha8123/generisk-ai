# Architecture

GeneRisk AI is a Streamlit app backed by SQLite, public annotation services, a scikit-learn classifier, and native vector PDF export. Dataset collection and model evaluation run outside the interactive app.

```mermaid
flowchart LR
    Browser["Streamlit browser"] --> App["Navigation and session state"]
    App --> Lookup["Single and batch variant lookup"]
    Lookup --> Sources["Bundled examples / public annotation APIs"]
    Lookup --> Evidence["Reported evidence and chromosome map"]
    Lookup --> ML["Calibrated classifier and SHAP"]
    App --> Family["Synthetic profiles and pedigrees"]
    Family --> DB["SQLite"]
    App --> Inheritance["Conditional Mendelian calculator"]
    App --> PDF["Vector PDF export"]
    Evidence --> PDF
    ML --> PDF
    Inheritance --> PDF
    DB --> PDF
    Training["Dataset and independent validation scripts"] --> Artifacts["Model + metadata + evaluation"]
    Artifacts --> ML
```

| Component | Responsibility |
| --- | --- |
| [App and pages](../app.py) | Manage navigation and session-scoped selections, model results, and generated PDF bytes. |
| [Variant parsing](../src/variant_workspace.py) and [annotations](../src/workspace_annotations.py) | Validate supported coordinates and alleles, split ALT alleles, match exact lookups, and report partial results. |
| [Model](../src/ml_classifier.py) and [SHAP](../src/explainability.py) | Verify the configured artifact digest and produce variant class estimates and statistical contributions. |
| [Mendelian calculator](../src/mendelian.py) and [pedigree](../src/pedigree.py) | Enumerate conditional outcomes and check explicitly recorded genotypes without using ML results. |
| [SQLite](../src/database.py) and [PDF export](../src/pdf_report.py) | Store synthetic records and generate reports with separately labeled evidence, model estimates, and family information. |

## Data boundaries

- **Local workspace** binds to loopback. Synthetic records persist in a local SQLite file shared by sessions connected to that file. Live annotation sends public identifiers or validated allele coordinates to providers.
- **Isolated demo** uses a separate in-memory SQLite database for each active browser session. It uses bundled records and a bundled sample VCF. Live provider requests and arbitrary uploads are disabled.
- VCF sample fields are ignored and VCF file contents are excluded from SQLite and provider requests. Bounded caches contain annotation lookups. PDF bytes stay in session memory until the user downloads them.
- Model integrity verification compares bytes with metadata before deserialization. An attacker who controls both files could replace both, so only use trusted artifacts and metadata.

See [deployment scope](DEPLOYMENT.md) for the remaining release conditions.
