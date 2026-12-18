"""
ML Variant Classifier inference module for GeneRisk AI.

Loads the locally trained scikit-learn pipeline and metadata, extracts
compatible features from combined variant data, and returns pathogenicity
classification results with explicit missing-feature and limitation handling.
"""

import hashlib
import io
import json
import os
from typing import Any, Dict, List, Optional
import joblib
import pandas as pd

from src.api_client import numeric_score

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEFAULT_MODEL_PATH = os.path.join(BASE_DIR, "models", "variant_classifier.joblib")
DEFAULT_METADATA_PATH = os.path.join(BASE_DIR, "models", "model_metadata.json")
DEFAULT_METRICS_PATH = os.path.join(BASE_DIR, "models", "evaluation_metrics.json")

NUMERIC_FEATURES = [
    "cadd_phred",
    "polyphen2_hdiv",
    "polyphen2_hvar",
    "sift_score",
    "allele_frequency",
]
CATEGORICAL_FEATURES = ["consequence"]
ALL_FEATURES = NUMERIC_FEATURES + CATEGORICAL_FEATURES


def extract_features_from_combined(data: Dict[str, Any]) -> Dict[str, Any]:
    """Extract ML input features from GeneticDataAPIClient.get_combined_data() output."""
    favor = data.get("favor") or {}
    myvariant = data.get("myvariant") or {}
    ensembl = data.get("ensembl") or {}

    cadd = numeric_score(myvariant.get("cadd_score"))
    if cadd is None:
        cadd = numeric_score(favor.get("cadd_phred"))

    def available_score(key, fallback):
        score = numeric_score(myvariant.get(key))
        return score if score is not None else numeric_score(favor.get(fallback))

    consequence = (
        myvariant.get("consequence")
        or ensembl.get("most_severe_consequence")
        or favor.get("exonic_category")
        or "unknown"
    )
    if isinstance(consequence, list):
        consequence = consequence[0] if consequence else "unknown"

    return {
        "cadd_phred": cadd,
        "polyphen2_hdiv": available_score("polyphen2_hdiv", "polyphen2_hdiv_score"),
        "polyphen2_hvar": available_score("polyphen2_hvar", "polyphen2_hvar_score"),
        "sift_score": available_score("sift_score", "sift_score"),
        "allele_frequency": numeric_score(myvariant.get("allele_frequency")),
        "consequence": str(consequence).lower(),
    }


class VariantMLClassifier:
    """Wrapper around the locally trained variant pathogenicity pipeline."""

    def __init__(
        self,
        model_path: str = DEFAULT_MODEL_PATH,
        metadata_path: str = DEFAULT_METADATA_PATH,
        metrics_path: str = DEFAULT_METRICS_PATH,
    ):
        self.model_path = model_path
        self.metadata_path = metadata_path
        self.metrics_path = metrics_path
        with open(self.metadata_path, "r", encoding="utf-8") as f:
            self.metadata = json.load(f)
        with open(self.metrics_path, "r", encoding="utf-8") as f:
            self.metrics = json.load(f)
        with open(self.model_path, "rb") as f:
            model_bytes = f.read()
        model_digest = hashlib.sha256(model_bytes).hexdigest()
        expected_digest = self.metadata.get("model_sha256")
        if expected_digest and expected_digest != model_digest:
            raise ValueError("Model checksum does not match the artifact recorded in model metadata.")
        self.pipeline = joblib.load(io.BytesIO(model_bytes))
        functional_path = os.path.join(os.path.dirname(self.metrics_path), "functional_validation.json")
        self.functional_validation = {}
        if os.path.isfile(functional_path):
            with open(functional_path, "r", encoding="utf-8") as f:
                report = json.load(f)
            if report.get("model_sha256") == model_digest:
                self.functional_validation = report

    def predict_variant(self, features: Dict[str, Any]) -> Dict[str, Any]:
        """Predict variant pathogenicity class if sufficient features are present."""
        core_scores = ["cadd_phred", "polyphen2_hdiv", "polyphen2_hvar", "sift_score"]
        if self.metadata.get("frequency_source"):
            core_scores.append("allele_frequency")
        present_core = [k for k in core_scores if features.get(k) is not None]
        missing_features = [k for k in ALL_FEATURES if features.get(k) is None]

        if not present_core:
            return {
                "status": "insufficient_data",
                "predicted_class": None,
                "predicted_label": "Insufficient Data",
                "pathogenic_probability": None,
                "present_features": present_core,
                "missing_features": missing_features,
                "model_version": self.metadata.get("model_version", "1.0.0"),
                "selected_model": self.metadata.get("selected_model", "Unknown"),
                "limitations": self.metadata.get("limitations", ""),
            }

        row = {k: features.get(k) for k in ALL_FEATURES}
        df_input = pd.DataFrame([row])

        pred = int(self.pipeline.predict(df_input)[0])
        prob = float(self.pipeline.predict_proba(df_input)[0][1])
        label = "Pathogenic / Likely Pathogenic" if pred == 1 else "Benign / Likely Benign"

        return {
            "status": "ok",
            "predicted_class": pred,
            "predicted_label": label,
            "pathogenic_probability": round(prob, 4),
            "present_features": present_core,
            "missing_features": missing_features,
            "model_version": self.metadata.get("model_version", "1.0.0"),
            "selected_model": self.metadata.get("selected_model", "Unknown"),
            "limitations": self.metadata.get("limitations", ""),
        }
