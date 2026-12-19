"""
Explainable AI (XAI) module for GeneRisk AI.

Provides global feature importance and individual prediction explanations
for the trained scikit-learn pipeline, clearly distinguishing statistical
feature contributions from biological causation.
"""

from typing import Any, Dict, List
from math import comb
import numpy as np
import pandas as pd
import plotly.graph_objects as go
from src.ml_classifier import ALL_FEATURES


def exact_shap(pipeline, features, background):
    """Interventional Shapley values for the calibrated probability.

    Each coalition replaces the excluded inputs with complete rows from the
    training background and averages model predictions over those rows.
    """
    columns = list(background.columns)
    count = len(columns)
    coalitions = np.arange(1 << count)
    included = ((coalitions[:, None] >> np.arange(count)) & 1).astype(bool)
    reference = background.to_numpy(dtype=object)
    target = np.array([features.get(column) for column in columns], dtype=object)
    samples = np.where(included[:, None, :], target, reference[None, :, :])
    frame = pd.DataFrame(samples.reshape(-1, count), columns=columns)
    for column in columns:
        if column != "consequence":
            frame[column] = pd.to_numeric(frame[column], errors="coerce")
    prob = pipeline.predict_proba(frame)[:, 1].reshape(len(coalitions), len(background)).mean(axis=1)
    sizes = included.sum(axis=1)
    contributions = {}
    for index, column in enumerate(columns):
        without = coalitions[~included[:, index]]
        weights = np.array([1 / (count * comb(count - 1, sizes[i])) for i in without])
        contributions[column] = float(weights @ (prob[without | (1 << index)] - prob[without]))
    return float(prob[0]), contributions


def get_global_feature_importance(pipeline) -> List[Dict[str, Any]]:
    """Return sorted global feature importance from the fitted classifier."""
    if hasattr(pipeline, "global_shap_"):
        return pipeline.global_shap_
    preprocessor = pipeline.named_steps["preprocessor"]
    clf = pipeline.named_steps["classifier"]

    try:
        feature_names = list(preprocessor.get_feature_names_out())
    except Exception:
        feature_names = [f"feature_{i}" for i in range(len(clf.coef_[0]) if hasattr(clf, "coef_") else len(clf.feature_importances_))]

    if hasattr(clf, "coef_"):
        importances = np.abs(clf.coef_[0])
    elif hasattr(clf, "feature_importances_"):
        importances = np.asarray(clf.feature_importances_)
    else:
        return []

    items = [
        {"feature": name.replace("num__", "").replace("cat__", ""), "importance": float(val)}
        for name, val in zip(feature_names, importances)
    ]
    items.sort(key=lambda x: x["importance"], reverse=True)
    return items[:10]


def explain_individual_prediction(pipeline, features: Dict[str, Any]) -> List[Dict[str, Any]]:
    """Compute local feature contributions for a single variant prediction."""
    if hasattr(pipeline, "shap_background_"):
        _, values = exact_shap(pipeline, features, pipeline.shap_background_)
        return [
            {
                "feature": feature,
                "contribution": value,
                "direction": "Toward Pathogenic" if value >= 0 else "Toward Benign",
            }
            for feature, value in sorted(values.items(), key=lambda item: abs(item[1]), reverse=True)
        ]
    preprocessor = pipeline.named_steps["preprocessor"]
    clf = pipeline.named_steps["classifier"]

    row = {k: features.get(k) for k in ALL_FEATURES}
    df_input = pd.DataFrame([row])
    X_trans = preprocessor.transform(df_input)
    if hasattr(X_trans, "toarray"):
        X_trans = X_trans.toarray()
    x_vec = X_trans[0]

    try:
        feature_names = list(preprocessor.get_feature_names_out())
    except Exception:
        feature_names = [f"feature_{i}" for i in range(len(x_vec))]

    if hasattr(clf, "coef_"):
        contribs = clf.coef_[0] * x_vec
        items = [
            {
                "feature": name.replace("num__", "").replace("cat__", ""),
                "contribution": float(val),
                "direction": "Toward Pathogenic" if val >= 0 else "Toward Benign",
            }
            for name, val in zip(feature_names, contribs)
            if abs(val) > 1e-6
        ]
        items.sort(key=lambda x: abs(x["contribution"]), reverse=True)
        return items[:8]

    return []


def plot_feature_importance(
    items: List[Dict[str, Any]], title: str, value_key: str = "importance", *, probability=False
) -> go.Figure:
    """Create a horizontal Plotly bar chart for global or local feature importance."""
    names = [x["feature"].replace("_", " ") for x in reversed(items)]
    vals = [x[value_key] for x in reversed(items)]
    colors = ["#A33855" if v > 0 else "#177A75" for v in vals] if value_key == "contribution" else "#416A9A"

    fig = go.Figure(go.Bar(
        x=vals,
        y=names,
        orientation="h",
        marker_color=colors,
    ))
    fig.update_layout(
        title=title,
        xaxis_title="Change in class probability" if probability else "Model-score contribution",
        xaxis_tickformat=".1%" if probability else None,
        yaxis={"automargin": True},
        height=350,
        margin={"l": 8, "r": 16, "t": 48, "b": 12},
    )
    return fig
