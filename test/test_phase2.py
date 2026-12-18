"""Phase 2 unit tests: dataset preprocessing, ML classifier, XAI, and DB persistence."""

import tempfile
from pathlib import Path
from scripts.prepare_dataset import _first_numeric, _normalize_label
from src.api_client import extract_population_frequency
from src.database import GeneRiskDatabase
from src.explainability import (
    explain_individual_prediction,
    exact_shap,
    get_global_feature_importance,
    plot_feature_importance,
)
from src.ml_classifier import VariantMLClassifier, extract_features_from_combined
from src.offline_data import get_offline_variant


def test_dataset_preprocessing_helpers():
    assert _normalize_label("Pathogenic") == 1
    assert _normalize_label(["Likely pathogenic"]) == 1
    assert _normalize_label("Benign") == 0
    assert _normalize_label("Likely benign") == 0
    assert _normalize_label("Uncertain significance") is None
    assert _normalize_label("Conflicting interpretations of pathogenicity") is None
    assert _normalize_label(None) is None

    assert _first_numeric([0.02, 0.05]) == 0.02
    assert _first_numeric("25.4") == 25.4
    assert _first_numeric(None) is None


def test_ml_classifier_prediction_and_insufficient_data():
    clf = VariantMLClassifier()
    assert clf.pipeline is not None
    assert "test_metrics" in clf.metrics

    # Valid pathogenic-like features
    res = clf.predict_variant({
        "cadd_phred": 32.0,
        "polyphen2_hdiv": 0.99,
        "polyphen2_hvar": 0.98,
        "sift_score": 0.0,
        "allele_frequency": 0.0001,
        "consequence": "missense_variant",
    })
    assert res["status"] == "ok"
    assert res["predicted_class"] in (0, 1)
    assert 0.0 <= res["pathogenic_probability"] <= 1.0

    # Offline record with all-None computational scores -> insufficient_data
    offline_rec = get_offline_variant("rs334")
    feats = extract_features_from_combined(offline_rec)
    res_insuff = clf.predict_variant(feats)
    assert res_insuff["status"] == "insufficient_data"
    assert res_insuff["pathogenic_probability"] is None


def test_explainability_outputs():
    clf = VariantMLClassifier()
    global_imp = get_global_feature_importance(clf.pipeline)
    assert len(global_imp) > 0
    fig_g = plot_feature_importance(global_imp, "Global", "importance")
    assert fig_g is not None

    local_exp = explain_individual_prediction(clf.pipeline, {
        "cadd_phred": 28.0,
        "polyphen2_hdiv": 0.9,
        "polyphen2_hvar": 0.85,
        "sift_score": 0.01,
        "allele_frequency": None,
        "consequence": "missense_variant",
    })
    assert len(local_exp) > 0
    fig_l = plot_feature_importance(local_exp, "Local", "contribution")
    assert fig_l is not None


def test_frequency_and_shap_probability_additivity():
    assert extract_population_frequency({
        "gnomad_exome": {"af": {"af": 0.0}},
        "gnomad_genome": {"af": {"af": 0.4}},
    }) == 0.0
    assert extract_population_frequency({
        "gnomad_exome": {"af": {"af": 2.0}},
        "gnomad_genome": {"af": {"af": 0.02}},
    }) == 0.02
    assert extract_population_frequency({}) is None
    classifier = VariantMLClassifier()
    features = extract_features_from_combined({
        "favor": {"bravo_af": 0.7},
        "myvariant": {"allele_frequency": 0.02, "cadd_score": 24, "consequence": "non_synonymous"},
    })
    assert features["allele_frequency"] == 0.02
    baseline, contributions = exact_shap(classifier.pipeline, features, classifier.pipeline.shap_background_)
    probability = classifier.predict_variant(features)["pathogenic_probability"]
    assert abs(baseline + sum(contributions.values()) - probability) < 0.0001
    gene_groups = list(map(set, classifier.metrics["split_genes"].values()))
    assert sum(map(len, gene_groups)) == len(set.union(*gene_groups))


def test_ml_prediction_database_persistence():
    with tempfile.TemporaryDirectory(dir=".", ignore_cleanup_errors=True) as tmp_dir:
        db = GeneRiskDatabase(str(Path(tmp_dir) / "ml_test.db"))
        row_id = db.log_ml_prediction(
            variant_id="rs429358",
            model_version="1.0.0",
            predicted_classification="Pathogenic / Likely Pathogenic",
            estimated_probability=0.91,
            limitations="Educational prototype only.",
        )
        assert row_id > 0
        rows = db.list_ml_predictions("rs429358")
        assert len(rows) == 1
        assert rows[0]["estimated_probability"] == 0.91
