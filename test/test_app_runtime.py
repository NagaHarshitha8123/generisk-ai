"""Streamlit AppTest runtime integration tests for all GeneRisk AI pages."""

import json
from pathlib import Path

from streamlit.testing.v1 import AppTest
from src.api_client import GeneticDataAPIClient
from src.offline_data import get_offline_variant
from src.database import GeneRiskDatabase
from src.pages_variant_workspace import SYNTHETIC_VCF

APP_PATH = Path(__file__).resolve().parents[1] / "app.py"

PAGES = [
    "Dashboard",
    "Genetic Explorer & ML Analysis",
    "Batch Variant Workspace",
    "Patient Profile",
    "Family History",
    "Inheritance Calculator",
    "Genetic Risk Interpretation",
    "Reports",
    "Analysis History",
    "Model Information",
    "About & Help",
]


def test_all_pages_render_without_exception(tmp_path, monkeypatch):
    monkeypatch.setenv("GENERISK_DB_PATH", str(tmp_path / "app.db"))
    at = AppTest.from_file(str(APP_PATH), default_timeout=90)
    at.run()
    assert not at.exception, f"Default Dashboard raised: {at.exception}"

    for page in PAGES:
        at.sidebar.radio[0].set_value(page).run()
        assert not at.exception, f"Page '{page}' raised: {at.exception}"


def test_offline_gene_search_uses_local_reference(tmp_path, monkeypatch):
    def forbidden(*args, **kwargs):
        raise AssertionError("Offline search attempted a public API request")

    monkeypatch.setenv("GENERISK_DB_PATH", str(tmp_path / "offline.db"))
    monkeypatch.setattr(GeneticDataAPIClient, "query_gene_to_rsid", forbidden)
    monkeypatch.setattr(GeneticDataAPIClient, "get_combined_data", forbidden)
    at = AppTest.from_file(str(APP_PATH), default_timeout=90).run()
    at.sidebar.radio[0].set_value("Genetic Explorer & ML Analysis").run()
    at.sidebar.checkbox[0].uncheck().run()
    next(button for button in at.button if button.label == "BRCA1").click().run()
    assert not at.exception
    assert {"Overview", "Export", "ML Analysis", "FAVOR Basic"} <= {tab.label for tab in at.tabs}
    assert at.session_state["last_variant_data"]["variant_id"] == "rs80357906"


def test_live_search_keeps_partial_provider_results(tmp_path, monkeypatch):
    monkeypatch.setenv("GENERISK_DB_PATH", str(tmp_path / "partial.db"))
    result = {**get_offline_variant("rs429358"), "favor": None}
    monkeypatch.setattr(GeneticDataAPIClient, "get_combined_data", lambda self, rsid: result)
    at = AppTest.from_file(str(APP_PATH), default_timeout=90).run()
    at.sidebar.radio[0].set_value("Genetic Explorer & ML Analysis").run()
    next(button for button in at.button if button.label == "rs429358").click().run()
    assert not at.exception
    overview = next(tab for tab in at.tabs if tab.label == "Overview")
    assert any("Clinical Information (ClinVar)" in item.value for item in overview.markdown)
    assert any("Genomic Context" in item.value for item in overview.markdown)


def test_model_information_shows_benchmark_and_functional_results(tmp_path, monkeypatch):
    monkeypatch.setenv("GENERISK_DB_PATH", str(tmp_path / "model.db"))
    at = AppTest.from_file(str(APP_PATH), default_timeout=90).run()
    at.sidebar.radio[0].set_value("Model Information").run()
    at.selectbox[0].set_value("Separately queried ClinVar genes").run()
    assert not at.exception
    metrics = {metric.label: metric.value for metric in at.metric}
    assert {"Precision", "Recall", "F1-score", "ROC-AUC"} <= metrics.keys()
    assert metrics["Spearman correlation with loss of abundance"] == "0.289"
    assert len(at.get("plotly_chart")) == 4


def test_batch_workspace_compares_variants_and_renders_chromosome_map(tmp_path, monkeypatch):
    monkeypatch.setenv("GENERISK_DB_PATH", str(tmp_path / "batch.db"))
    at = AppTest.from_file(str(APP_PATH), default_timeout=90).run()
    at.sidebar.radio[0].set_value("Batch Variant Workspace").run()
    next(radio for radio in at.radio if radio.label == "Input type").set_value("Public rsIDs").run()
    next(item for item in at.text_area if item.label == "Public rsIDs").set_value("rs334, rs429358")
    next(button for button in at.button if button.label == "Analyze batch").click().run()
    assert not at.exception
    assert {tab.label for tab in at.tabs} == {"Evidence", "Compare variants", "Chromosome map", "ML predictions"}
    evidence = next(tab for tab in at.tabs if tab.label == "Evidence").dataframe[0].value
    assert evidence["Status"].tolist() == ["Annotated", "Annotated"]
    assert "ML class probability" not in evidence.columns
    charts = at.get("plotly_chart")
    assert len(charts) == 1
    assert json.loads(charts[0].proto.spec)["layout"]["yaxis"]["type"] == "category"


def test_synthetic_vcf_upload_requires_confirmation(tmp_path, monkeypatch):
    from types import SimpleNamespace
    import streamlit as st

    monkeypatch.setenv("GENERISK_DB_PATH", str(tmp_path / "upload.db"))
    fake_upload = SimpleNamespace(
        size=len(SYNTHETIC_VCF.encode()),
        getvalue=lambda: SYNTHETIC_VCF.encode(),
    )
    monkeypatch.setattr(st, "file_uploader", lambda *args, **kwargs: fake_upload)

    at = AppTest.from_file(str(APP_PATH), default_timeout=90).run()
    at.sidebar.radio[0].set_value("Batch Variant Workspace").run()
    next(button for button in at.button if button.label == "Analyze batch").click().run()
    assert any("confirm" in error.value for error in at.error)
    next(item for item in at.checkbox if item.label == "This file contains synthetic records").check()
    next(button for button in at.button if button.label == "Analyze batch").click().run()
    evidence = next(tab for tab in at.tabs if tab.label == "Evidence").dataframe[0].value
    assert evidence["Resolved variant"].tolist() == ["rs334", "rs429358"]
    assert not at.exception


def test_three_generation_pedigree_saves_for_the_active_patient(tmp_path, monkeypatch):
    path = tmp_path / "family.db"
    monkeypatch.setenv("GENERISK_DB_PATH", str(path))
    at = AppTest.from_file(str(APP_PATH), default_timeout=90).run()
    at.sidebar.radio[0].set_value("Family History").run()
    next(button for button in at.button if button.label == "Save and analyze pedigree").click().run()
    assert not at.exception
    assert not at.error, [error.value for error in at.error]
    active = at.session_state["active_patient_id"]
    assert len(GeneRiskDatabase(str(path)).get_pedigree(active)["family"]) == 7


def test_dashboard_shortcut_generates_research_report(tmp_path, monkeypatch):
    path = tmp_path / "reports.db"
    monkeypatch.setenv("GENERISK_DB_PATH", str(path))
    at = AppTest.from_file(str(APP_PATH), default_timeout=90).run()
    next(button for button in at.button if button.label == "Open reports").click().run()
    assert at.sidebar.radio[0].value == "Reports"
    at.text_input[0].set_value("Synthetic evidence review")
    next(button for button in at.button if button.label == "Generate PDF report").click().run()
    assert not at.exception
    assert not at.error
    assert at.session_state["last_pdf_bytes"].startswith(b"%PDF-")
    assert GeneRiskDatabase(str(path)).list_reports()[0]["report_title"] == "Synthetic evidence review"
