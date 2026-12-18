# GeneRisk AI final implementation verification

**Verified 17 December 2026** · **Branch** `feature/generisk-v2` · **Target** educational research with synthetic records

## Verification results

| Check | Result |
| --- | --- |
| Unit and integration suite | **84 passed** on Windows with Python 3.11. |
| Statement coverage | **85%** across `src`, measured with coverage.py. The app entrypoint and dataset training scripts are outside that coverage calculation. |
| Mendelian calculations | All **30 supported parental pairings** verified across autosomal dominant, autosomal recessive, X-linked dominant, and X-linked recessive modes. Tests check independent transmission formulas, probability totals, reversed heterozygotes, and malformed or unknown inputs. |
| Browser end to end | Edge loaded the dashboard and processed a synthetic VCF upload with consent. The workflow displayed the chromosome plot, saved a three-generation pedigree, performed offline lookup, and downloaded a valid PDF for the selected synthetic patient. |
| Model and reports | Tests cover artifact rejection before deserialization, calibrated SHAP additivity, absence of overlap between gene partitions, separate benchmark displays, and PDF evidence, model limitations, pedigree graphics, and source links. |
| Security and data separation | Tests cover per-session in-memory isolation, disabled uploads and live queries in hosted-demo mode, SQLite foreign keys, sanitized provider failures, and input and redirect handling. `pip check` found no broken requirements. The dependency audit returned no known advisories for the installed app and test environment at the time of verification. |
| Linux runtime dependencies | The pinned requirements resolved to Linux x86-64 Python 3.11 wheels in a dry run. |
| Live public annotation | FAVOR and MyVariant.info returned data for `rs429358`; MyVariant.info resolved the exact GRCh38 allele. The Ensembl variation request timed out in that combined smoke test and the other provider results remained available. |
| Container and hosted execution | Docker was unavailable locally. The GitHub workflow defines the Linux container check. The candidate managed-host configuration remains local pending license clearance. |

## Genetic and educational scope

The calculator produces theoretical probabilities under the selected single-gene model. The X-linked calculation assumes equal weighting of modeled XX and XY outcomes. The app presents reported evidence, model output, and conditional inheritance probabilities in separate views and report sections. Educational-use wording appears across the workspace, the interpretation views, and PDF reports. These results do not establish individual disease risk. [MedlinePlus inheritance reference](https://medlineplus.gov/genetics/understanding/inheritance/riskassessment/)

The v2 classifier and its previously measured validation remain documented in the [model card](docs/MODEL_CARD.md) and [validation report](MODEL_VALIDATION_REPORT.md). This release check did not retrain the model.

## Implemented protections

- Local mode binds to loopback, with cross-origin and XSRF protections enabled and usage telemetry disabled.
- Isolated demo mode keeps synthetic patient and report history in separate in-memory databases. It uses bundled inputs and offline annotations.
- Live request sources use validated identifiers and redirect controls. Provider logs omit raw identifiers, URLs, and response details. Common database, variant, and environment files are ignored by Git. Previous commits may still contain historical databases.
- The bundled model checksum is verified before deserialization. Downloaded PDFs and locally supplied files remain the operator's responsibility.

## Release status and artifacts

The upstream README references MIT terms, but the GitHub license endpoint returned HTTP 404 and the available repository root contains no corresponding notice. Redistribution clearance for the bundled model and sample responses is also open. The [deployment guide](docs/DEPLOYMENT.md) records the Streamlit Community Cloud candidate settings and release prerequisites. No deployment was published.

- [Architecture](docs/ARCHITECTURE.md)
- [Model card](docs/MODEL_CARD.md)
- [Attribution and licensing](ATTRIBUTION.md)
- [Verified browser screenshots](screenshots/)


## Post-audit compatibility fix (18 December 2026)

- Removed unsupported `max_upload_size=1` keyword argument from `st.file_uploader` in `src/pages_variant_workspace.py` while preserving the `MAX_BYTES` (256 KiB) size check.
- Updated `test/test_app_runtime.py` and `test/test_release_verification.py` to avoid unsupported `AppTest.file_uploader` attribute access.
- Re-ran the full suite: **84 passed in 91.94s** (`pytest --basetemp=.pytest_tmp`).
