"""
Explainable AI (XAI) module for GeneRisk AI.

Provides global feature importance and individual prediction explanations
for the trained scikit-learn pipeline, clearly distinguishing statistical
feature contributions from biological causation.
"""

from typing import Any, Dict, List
import numpy as np
import pandas as pd
import plotly.graph_objects as go
from src.ml_classifier import ALL_FEATURES


def get_global_feature_importance(pipeline) -> List[Dict[str, Any]]:
    """Return sorted global feature importance from the fitted classifier."""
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


def plot_feature_importance(items: List[Dict[str, Any]], title: str, value_key: str = "importance") -> go.Figure:
    """Create a horizontal Plotly bar chart for global or local feature importance."""
    names = [x["feature"] for x in reversed(items)]
    vals = [x[value_key] for x in reversed(items)]
    colors = ["#e06c75" if v >= 0 else "#61afef" for v in vals]

    fig = go.Figure(go.Bar(
        x=vals,
        y=names,
        orientation="h",
        marker_color=colors,
    ))
    fig.update_layout(
        title=title,
        xaxis_title="Statistical Contribution / Importance",
        yaxis_title="Feature",
        height=350,
        plot_bgcolor="rgba(250,250,250,0.5)",
        paper_bgcolor="rgba(0,0,0,0)",
    )
    return fig
