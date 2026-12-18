# GeneRisk AI audit report

Audit date **17 December 2026** · Branch **feature/generisk-v2** · Scope **application, data and ML flows, training scripts, tests, dependencies, Docker, CI, and third-party attribution**

## Findings and remediation

| Area | Finding | Fix |
| --- | --- | --- |
| Dependency security | The original pinned requirements returned 178 advisory entries across 11 packages. The total includes duplicate advisory records. A separate scan also flagged the packaging tools bundled with the temporary Python 3.11 environment. | Upgraded vulnerable dependencies, removed packages no longer required by Streamlit, separated runtime and test packages, and pinned the resolved dependency set. Docker and CI install patched versions of pip and setuptools. |
| Offline and partial results | Offline gene searches could call an external API and local reference records bypassed the analysis tabs. Missing FAVOR data could hide available ClinVar and Ensembl summaries. | Offline mode resolves bundled records locally and displays both reference analysis and raw sample tabs. Provider summaries render independently. Numeric annotations handle non-finite values and preserve valid zeroes. |
| Input and exports | Gene lookups accepted arbitrary query text. Local fixture loading accepted path components. Spreadsheet exports could interpret external strings as formulas. Report search accidentally treated the query as a regular expression, and downloads from a previously selected patient could remain visible. | Validate search identifiers and fixture basenames, cap variant-cache entries, escape formula-like CSV strings, use literal report filtering, and scope PDF downloads to the selected patient. |
| SQLite and patient workflow | Connections were left open after transactions. Patient IDs based on the number of rows could collide after deletion. Changing the active patient could leave stale selection state. | Close every connection, allocate codes under a write transaction, and keep the selector synchronized. Added tests with isolated SQLite databases. |
| Temporary files and redundant code | Six test databases were tracked. Thirty-seven additional local temporary directories contained only test databases. The application database was also tracked. A superseded dashboard and unused imports remained. | Removed committed test artifacts from the branch and removed the verified local test directories. Untracked the application database while retaining its local copy, and removed the redundant dashboard and unused imports. Earlier Git commits still contain the original tracked SQLite files. |
| Docker | The ignore file had a .txt extension, the build copied the full working tree, and Compose exposed the port on all interfaces without a persistent database volume. | Use an actual .dockerignore and explicit copies, run as a non-root user, persist SQLite in a named volume, and bind the host port to loopback. The health check uses Python's standard library. |
| Automation | The repository had no automated test workflow. | GitHub Actions runs Python 3.11 tests on Windows and Linux, scans dependencies, and builds and health-checks Docker on Linux. Actions use release commit SHAs with read-only repository permissions. |
| Licensing and provenance | The upstream project refers to MIT terms but its reviewed root did not show the cited license file. The sample responses and trained model use data with provider-specific terms. | Updated [attribution](ATTRIBUTION.md) and [dataset notes](data/DATASET_README.md) to identify sources, key dependency licenses, and the terms that require confirmation. |

## Verification

- Full suite on Windows with Python 3.11 and the updated dependencies. **37 passed**. The three warnings came from scikit-learn omitting the model's entirely missing training allele-frequency feature.
- `pip check` found no dependency conflicts. `pip-audit` found no known advisories in the final isolated environment, including its packaging tools.
- A local Streamlit smoke test returned HTTP 200 for the home page and health endpoint. App tests rendered all ten pages and exercised offline gene search and partial provider results.
- Git whitespace checks passed. Changes are local to the feature branch and await review.

## Open items for release

- Confirm the upstream copyright and license notice and the redistribution terms for the bundled model and sample data. [Original repository](https://github.com/dingonewen/genetic_data_explorer/), [MyVariant.info data sources](https://docs.myvariant.info/en/latest/doc/data_source.html), [dbNSFP terms](https://www.dbnsfp.org/license/)
- Docker is unavailable on the audit workstation. A container build and health check are configured in GitHub Actions and await the first workflow run.
- This is a trusted, synthetic-data workspace. SQLite is shared by sessions, and joblib deserializes the local model artifact. Keep access limited to trusted users and use model artifacts from a trusted checkout or your own training run.
- Removed three redundant diagnostics that printed provider failures and still passed. Automated tests assert mocked provider behavior. Live API availability was outside the final automated run.
