"""Release checks for inheritance, artifact integrity and demo session boundaries."""

from itertools import product
import json
from pathlib import Path
import sqlite3

import pytest
import requests
from streamlit.testing.v1 import AppTest

from src.database import GeneRiskDatabase
from src.api_client import GeneticDataAPIClient
from src.mendelian import calculate_mendelian_inheritance
from src.ml_classifier import VariantMLClassifier

ROOT = Path(__file__).resolve().parents[1]
AUTOSOMAL = ("AA", "Aa", "aa")
MATERNAL_X = ("X^A X^A", "X^A X^a", "X^a X^a")
PATERNAL_X = ("X^A Y", "X^a Y")


@pytest.mark.parametrize("mode,first,second", [
    *product(("autosomal_dominant", "autosomal_recessive"), AUTOSOMAL, AUTOSOMAL),
    *product(("x_linked_dominant", "x_linked_recessive"), MATERNAL_X, PATERNAL_X),
])
def test_mendelian_probabilities_against_transmission_rules(mode, first, second):
    result = calculate_mendelian_inheritance(mode, first, second)
    assert result["status"] == "ok"
    assert sum(result["genotype_probabilities"].values()) == 1
    phenotype = result["phenotype_probabilities"]
    assert sum(phenotype.values()) == 1

    if mode.startswith("autosomal"):
        maternal = first.count("A") / 2
        paternal = second.count("A") / 2
        no_a_allele = (1 - maternal) * (1 - paternal)
        affected = 1 - no_a_allele if mode.endswith("dominant") else no_a_allele
        carrier = (maternal * (1 - paternal) + (1 - maternal) * paternal) if mode.endswith("recessive") else 0
    else:
        maternal = first.count("^A") / 2
        paternal = int("^A" in second)
        affected = maternal / 2 + (1 if paternal else maternal) / 2 if mode.endswith("dominant") else (
            (1 - maternal) / 2 + ((1 - maternal) / 2 if not paternal else 0)
        )
        carrier = (1 - maternal if paternal else maternal) / 2 if mode.endswith("recessive") else 0
    assert phenotype == {
        "affected_conditional": affected,
        "carrier_conditional": carrier,
        "unaffected_conditional": 1 - affected - carrier,
    }


def test_unknown_and_equivalent_genotype_inputs():
    assert calculate_mendelian_inheritance("autosomal_recessive", 42, "aa")["status"] == "insufficient_information"
    assert calculate_mendelian_inheritance("autosomal_recessive", "aA", "Aa") == (
        calculate_mendelian_inheritance("autosomal_recessive", "Aa", "Aa")
    )
    assert calculate_mendelian_inheritance("x_linked_recessive", "X^a X^A", "Y X^A") == (
        calculate_mendelian_inheritance("x_linked_recessive", "X^A X^a", "X^A Y")
    )


def test_mismatched_model_bytes_never_reach_deserialization(tmp_path, monkeypatch):
    artifact = tmp_path / "model.joblib"
    artifact.write_bytes(b"invalid model fixture")
    metadata = tmp_path / "metadata.json"
    metadata.write_text(json.dumps({"model_sha256": "0" * 64}), encoding="utf-8")
    metrics = tmp_path / "metrics.json"
    metrics.write_text("{}", encoding="utf-8")

    def forbidden(*args, **kwargs):
        pytest.fail("Checksum mismatch must be rejected before joblib.load")

    monkeypatch.setattr("src.ml_classifier.joblib.load", forbidden)
    with pytest.raises(ValueError, match="checksum"):
        VariantMLClassifier(str(artifact), str(metadata), str(metrics))


def test_session_demo_uses_independent_ephemeral_databases(tmp_path, monkeypatch):
    monkeypatch.setenv("GENERISK_SESSION_DEMO", "true")
    database_file = tmp_path / "should-not-be-created.db"
    monkeypatch.setenv("GENERISK_DB_PATH", str(database_file))
    first = AppTest.from_file(str(ROOT / "app.py"), default_timeout=90).run()
    second = AppTest.from_file(str(ROOT / "app.py"), default_timeout=90).run()
    for app in (first, second):
        assert not app.exception
        assert not any(option.label == "Use Real API" for option in app.sidebar.checkbox)
    first_db = first.session_state["private_demo_database"]
    second_db = second.session_state["private_demo_database"]
    first_db.create_patient(None, "Session A test record")
    assert len(first_db.list_patients()) == len(second_db.list_patients()) + 1
    assert not database_file.exists()
    first.sidebar.radio[0].set_value("Batch Variant Workspace").run()
    assert not first.get("file_uploader")
    assert not any(option.label == "Query public annotation services" for option in first.checkbox)
    next(button for button in first.button if button.label == "Analyze batch").click().run()
    assert not first.exception
    assert {row["Resolved variant"] for row in first.session_state["variant_workspace_results"][0]} == {"rs334", "rs429358"}


def test_memory_database_uses_sql_constraints_without_a_disk_file():
    db = GeneRiskDatabase(":memory:")
    pid = db.create_patient("DEMO-SECURITY", "Example ' synthetic record")
    assert db.get_patient(pid)["display_name"] == "Example ' synthetic record"
    with pytest.raises(sqlite3.IntegrityError):
        db.create_report(pid + 100, "Orphan report")
    assert db.list_reports() == []


def test_provider_boundary_rejects_invalid_identifiers_and_redacts_failures(monkeypatch, caplog):
    requests_seen = []

    def offline(url, **kwargs):
        requests_seen.append(kwargs)
        raise requests.ConnectionError("sensitive diagnostic fixture")

    monkeypatch.setattr(requests, "get", offline)
    client = GeneticDataAPIClient()
    assert client.get_favor_data("RX UNKNOWN") is None
    assert client.get_ensembl_data("unknown") is None
    assert client.get_myvariant_data("unknown") is None
    assert not requests_seen
    assert client.get_favor_data("rs334") is None
    assert requests_seen[0]["allow_redirects"] is False
    assert "sensitive diagnostic fixture" not in caplog.text
    assert "rs334" not in caplog.text
