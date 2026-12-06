"""
Model training and evaluation script for GeneRisk AI.

Trains and compares Logistic Regression, Random Forest, and Gradient Boosting
using an 80:20 GroupShuffleSplit grouped by gene, cross-validation on the
training set only, and saves the best pipeline + metrics + metadata.
"""

import json
import os
from datetime import datetime, timezone
import joblib
import numpy as np
import pandas as pd
from sklearn.compose import ColumnTransformer
from sklearn.ensemble import GradientBoostingClassifier, RandomForestClassifier
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    accuracy_score,
    classification_report,
    confusion_matrix,
    f1_score,
    precision_score,
    recall_score,
    roc_auc_score,
)
from sklearn.model_selection import GroupKFold, GroupShuffleSplit, cross_val_score
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import OneHotEncoder, StandardScaler

NUMERIC_FEATURES = [
    "cadd_phred",
    "polyphen2_hdiv",
    "polyphen2_hvar",
    "sift_score",
    "allele_frequency",
]
CATEGORICAL_FEATURES = ["consequence"]
ALL_FEATURES = NUMERIC_FEATURES + CATEGORICAL_FEATURES
RANDOM_STATE = 42


def build_preprocessor() -> ColumnTransformer:
    numeric_pipe = Pipeline([
        ("imputer", SimpleImputer(strategy="median")),
        ("scaler", StandardScaler()),
    ])
    categorical_pipe = Pipeline([
        ("imputer", SimpleImputer(strategy="constant", fill_value="unknown")),
        ("onehot", OneHotEncoder(handle_unknown="ignore")),
    ])
    return ColumnTransformer(
        transformers=[
            ("num", numeric_pipe, NUMERIC_FEATURES),
            ("cat", categorical_pipe, CATEGORICAL_FEATURES),
        ]
    )


def train_and_evaluate(
    dataset_path: str = "data/training_variants.csv",
    model_path: str = "models/variant_classifier.joblib",
    metrics_path: str = "models/evaluation_metrics.json",
    metadata_path: str = "models/model_metadata.json",
) -> dict:
    df = pd.read_csv(dataset_path)
    X = df[ALL_FEATURES]
    y = df["label"].astype(int)
    groups = df["gene"].fillna("UNKNOWN")

    gss = GroupShuffleSplit(n_splits=1, test_size=0.2, random_state=RANDOM_STATE)
    train_idx, test_idx = next(gss.split(X, y, groups))

    X_train, X_test = X.iloc[train_idx], X.iloc[test_idx]
    y_train, y_test = y.iloc[train_idx], y.iloc[test_idx]
    groups_train = groups.iloc[train_idx]

    candidates = {
        "LogisticRegression": LogisticRegression(
            max_iter=1000, class_weight="balanced", random_state=RANDOM_STATE
        ),
        "RandomForest": RandomForestClassifier(
            n_estimators=200, class_weight="balanced", random_state=RANDOM_STATE, n_jobs=-1
        ),
        "GradientBoosting": GradientBoostingClassifier(
            n_estimators=150, random_state=RANDOM_STATE
        ),
    }

    gkf = GroupKFold(n_splits=min(5, groups_train.nunique()))
    cv_results = {}
    best_name = None
    best_cv_auc = -1.0

    for name, clf in candidates.items():
        pipe = Pipeline([
            ("preprocessor", build_preprocessor()),
            ("classifier", clf),
        ])
        scores = cross_val_score(
            pipe, X_train, y_train, cv=gkf, groups=groups_train, scoring="roc_auc"
        )
        mean_auc = float(np.mean(scores))
        cv_results[name] = {
            "cv_roc_auc_mean": round(mean_auc, 4),
            "cv_roc_auc_std": round(float(np.std(scores)), 4),
        }
        if mean_auc > best_cv_auc:
            best_cv_auc = mean_auc
            best_name = name

    best_pipeline = Pipeline([
        ("preprocessor", build_preprocessor()),
        ("classifier", candidates[best_name]),
    ])
    best_pipeline.fit(X_train, y_train)

    y_pred = best_pipeline.predict(X_test)
    y_prob = best_pipeline.predict_proba(X_test)[:, 1]

    metrics = {
        "selected_model": best_name,
        "cv_comparison": cv_results,
        "dataset_total_samples": int(len(df)),
        "train_samples": int(len(X_train)),
        "test_samples": int(len(X_test)),
        "class_distribution": {str(k): int(v) for k, v in y.value_counts().to_dict().items()},
        "test_metrics": {
            "accuracy": round(float(accuracy_score(y_test, y_pred)), 4),
            "precision": round(float(precision_score(y_test, y_pred, zero_division=0)), 4),
            "recall": round(float(recall_score(y_test, y_pred, zero_division=0)), 4),
            "f1_score": round(float(f1_score(y_test, y_pred, zero_division=0)), 4),
            "roc_auc": round(float(roc_auc_score(y_test, y_prob)), 4),
        },
        "confusion_matrix": confusion_matrix(y_test, y_pred).tolist(),
        "classification_report": classification_report(y_test, y_pred, output_dict=True),
    }

    metadata = {
        "model_version": "1.0.0",
        "selected_model": best_name,
        "trained_at_utc": datetime.now(timezone.utc).isoformat(),
        "random_state": RANDOM_STATE,
        "features": ALL_FEATURES,
        "numeric_features": NUMERIC_FEATURES,
        "categorical_features": CATEGORICAL_FEATURES,
        "target_classes": {"0": "Benign / Likely Benign", "1": "Pathogenic / Likely Pathogenic"},
        "limitations": (
            "Trained on ClinVar-labelled variants using pre-computed in-silico scores. "
            "Model-estimated class probability reflects variant pathogenicity classification, "
            "NOT the probability that an individual will develop a disease."
        ),
    }

    os.makedirs(os.path.dirname(os.path.abspath(model_path)), exist_ok=True)
    joblib.dump(best_pipeline, model_path)
    with open(metrics_path, "w", encoding="utf-8") as f:
        json.dump(metrics, f, indent=2)
    with open(metadata_path, "w", encoding="utf-8") as f:
        json.dump(metadata, f, indent=2)

    print(f"Selected model: {best_name} (CV ROC-AUC={best_cv_auc:.4f})")
    print("Test metrics:", metrics["test_metrics"])
    return metrics


if __name__ == "__main__":
    train_and_evaluate()
