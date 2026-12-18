FROM python:3.11-slim

ENV PYTHONUNBUFFERED=1 PYTHONDONTWRITEBYTECODE=1 GENERISK_DB_PATH=/var/lib/generisk/generisk.db
WORKDIR /app

COPY requirements.txt .
RUN python -m pip install --no-cache-dir --only-binary=:all: pip==26.3.1 setuptools==84.1.0 \
    && python -m pip install --no-cache-dir --only-binary=:all: -r requirements.txt \
    && useradd --create-home --uid 1000 appuser \
    && install -d -o appuser -g appuser /var/lib/generisk

COPY app.py ATTRIBUTION.md ./
COPY .streamlit/config.toml .streamlit/
COPY src/*.py src/
COPY models/*.json models/variant_classifier.joblib models/
COPY mock_data/*.json mock_data/

USER appuser
EXPOSE 8501
HEALTHCHECK --interval=30s --timeout=5s --start-period=15s --retries=3 \
    CMD ["python", "-c", "from urllib.request import urlopen; urlopen('http://127.0.0.1:8501/_stcore/health', timeout=3).close()"]

CMD ["python", "-m", "streamlit", "run", "app.py", "--server.port=8501", "--server.address=0.0.0.0"]
