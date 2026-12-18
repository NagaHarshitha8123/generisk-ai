# Deployment

## Local verification

Use Python 3.11 and install the pinned runtime dependencies.

```powershell
python -m venv venv
.\venv\Scripts\python.exe -m pip install -r requirements.txt
.\venv\Scripts\python.exe -m streamlit run app.py
```

Open [http://127.0.0.1:8501](http://127.0.0.1:8501). Local SQLite data defaults to `data/generisk.db`. You can select a different trusted local path with `GENERISK_DB_PATH`. Do not use real patient files or identifiers.

Preview the isolated hosting behavior locally.

```powershell
$env:GENERISK_SESSION_DEMO = "true"
.\venv\Scripts\python.exe -m streamlit run app.py
```

Each browser session gets a separate in-memory database, bundled lookup data, and a sample VCF. Live API calls, arbitrary file uploads, and shared persistent storage are disabled in this mode. Generated reports can still be downloaded.

Docker Compose provides a local option with loopback-only port mapping and a named SQLite volume.

```powershell
docker compose up --build --wait
```

Use `docker compose down` to stop the service while retaining the volume. The workflow configures a container build and health check on Linux. Docker was unavailable on the Windows verification host.

## Free hosting candidate after license clearance

Streamlit Community Cloud is the candidate. Release prerequisites are documented in [ATTRIBUTION.md](../ATTRIBUTION.md). The candidate has not been published. Confirm the upstream notice and permission, clear the model and fixtures for the intended use or replace them with explicitly permitted assets, and take a fresh review of the release snapshot and its Git history before publishing anything.

| Candidate setting | Value |
| --- | --- |
| GitHub source | A cleared release branch or clean repository snapshot |
| Entrypoint | `app.py` |
| Python | 3.11 |
| Dependency file | `requirements.txt` |
| Streamlit secret | `GENERISK_SESSION_DEMO = true` |
| Server binding | Keep loopback in the local configuration. If the host requires external binding, configure it for the hosted release only. |
| Data and access | Synthetic sample records only. Start with private/invited access during verification. |

After clearance, check two independent browser sessions, confirm that uploads and public API queries are absent, generate and download a sample PDF, and confirm the platform health check. Community Cloud does not guarantee durable local disk storage. The candidate uses in-memory session state by design. [Community Cloud deployment](https://docs.streamlit.io/deploy/streamlit-community-cloud/deploy-your-app/deploy), [secrets settings](https://docs.streamlit.io/deploy/streamlit-community-cloud/deploy-your-app/secrets-management), [storage behavior](https://docs.streamlit.io/develop/concepts/connections/connecting-to-data)
