"""Train, calibrate, and evaluate the GeneRisk AI educational classifier."""
import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import sys

import joblib
import numpy as np
import pandas as pd
from sklearn.calibration import CalibratedClassifierCV, calibration_curve
from sklearn.compose import ColumnTransformer
from sklearn.ensemble import GradientBoostingClassifier, RandomForestClassifier
from sklearn.frozen import FrozenEstimator
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    accuracy_score, brier_score_loss, classification_report, confusion_matrix,
    f1_score, log_loss, precision_score, recall_score, roc_auc_score, roc_curve,
)
from sklearn.model_selection import StratifiedGroupKFold, cross_val_score
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import OneHotEncoder, StandardScaler

if not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from src.explainability import exact_shap
from src.ml_classifier import ALL_FEATURES, CATEGORICAL_FEATURES, NUMERIC_FEATURES

RANDOM_STATE = 42
IDENTIFIERS = ("variant_id", "clinvar_allele_id", "rsid")


def build_preprocessor(features=ALL_FEATURES):
    numeric = [feature for feature in NUMERIC_FEATURES if feature in features]
    return ColumnTransformer([
        ("num", Pipeline([
            ("imputer", SimpleImputer(strategy="median", keep_empty_features=True)),
            ("scaler", StandardScaler()),
        ]), numeric),
        ("cat", OneHotEncoder(handle_unknown="ignore"), CATEGORICAL_FEATURES),
    ])


def load_cohort(path):
    frame = pd.read_csv(path, dtype={key: "string" for key in IDENTIFIERS})
    required = set(ALL_FEATURES) | set(IDENTIFIERS) | {"label", "gene", "genome_assembly"}
    if missing := required - set(frame):
        raise ValueError(f"{path} is missing columns: {sorted(missing)}")
    if set(frame["genome_assembly"].dropna()) != {"GRCh37"} or frame["genome_assembly"].isna().any():
        raise ValueError(f"{path} must use the MyVariant GRCh37 allele coordinate system.")
    if not frame["label"].isin([0, 1]).all():
        raise ValueError(f"{path} must have binary labels for every row.")
    frame = frame.dropna(subset=["variant_id", "clinvar_allele_id", "gene"]).copy()
    for key in IDENTIFIERS:
        grouped = frame.groupby(key)
        conflicts = grouped["label"].transform("nunique").gt(1) | grouped["gene"].transform("nunique").gt(1)
        frame = frame.loc[~conflicts]
    frame = frame.drop_duplicates("variant_id").drop_duplicates("clinvar_allele_id")
    for feature in NUMERIC_FEATURES:
        frame[feature] = pd.to_numeric(frame[feature], errors="coerce").replace([np.inf, -np.inf], np.nan)
    frame["allele_frequency"] = frame["allele_frequency"].where(frame["allele_frequency"].between(0, 1))
    frame["consequence"] = frame["consequence"].fillna("unknown").astype(str).str.lower()
    return frame.dropna(subset=NUMERIC_FEATURES, how="all").reset_index(drop=True)


def grouped_split(frame, folds, seed):
    splitter = StratifiedGroupKFold(n_splits=folds, shuffle=True, random_state=seed)
    for a, b in splitter.split(frame, frame.label, frame.gene):
        left, right = frame.iloc[a], frame.iloc[b]
        if left.label.nunique() == right.label.nunique() == 2:
            return left, right
    raise ValueError("Cannot find a gene-disjoint partition with both classes.")


def fit_calibrated(training, calibration, classifier, features=ALL_FEATURES):
    transform = build_preprocessor(features)
    x_train = transform.fit_transform(training[features])
    classifier.fit(x_train, training.label)
    calibration_model = CalibratedClassifierCV(FrozenEstimator(classifier), method="sigmoid")
    calibration_model.fit(transform.transform(calibration[features]), calibration.label)
    return Pipeline([("preprocessor", transform), ("classifier", calibration_model)])


def evaluate(model, frame, features=ALL_FEATURES):
    x = frame[features]
    y = frame.label
    probabilities = model.predict_proba(x)[:, 1]
    predictions = (probabilities >= 0.5).astype(int)
    fpr, tpr, _ = roc_curve(y, probabilities)
    fraction, mean_probability = calibration_curve(y, probabilities, n_bins=10)
    return {
        "samples": len(frame),
        "genes": int(frame.gene.nunique()),
        "class_distribution": {str(k): int(v) for k, v in y.value_counts().items()},
        "frequency_observed": int(frame.allele_frequency.notna().sum()),
        "test_metrics": {
            "accuracy": float(accuracy_score(y, predictions)),
            "precision": float(precision_score(y, predictions, zero_division=0)),
            "recall": float(recall_score(y, predictions, zero_division=0)),
            "f1_score": float(f1_score(y, predictions, zero_division=0)),
            "roc_auc": float(roc_auc_score(y, probabilities)),
            "brier_score": float(brier_score_loss(y, probabilities)),
            "log_loss": float(log_loss(y, probabilities)),
        },
        "confusion_matrix": confusion_matrix(y, predictions, labels=[0, 1]).tolist(),
        "classification_report": classification_report(y, predictions, labels=[0, 1], output_dict=True, zero_division=0),
        "roc_curve": {"fpr": fpr.tolist(), "tpr": tpr.tolist()},
        "reliability_curve": {"mean_probability": mean_probability.tolist(), "observed_fraction": fraction.tolist()},
    }


def train_and_evaluate(
    dataset_path="data/training_variants_v2.csv",
    model_path="models/variant_classifier.joblib",
    metrics_path="models/evaluation_metrics.json",
    metadata_path="models/model_metadata.json",
    benchmark_path="data/benchmark_variants_v2.csv",
):
    development = load_cohort(dataset_path)
    benchmark = load_cohort(benchmark_path)
    before_overlap = len(benchmark)
    benchmark = benchmark.loc[~benchmark.gene.isin(development.gene)]
    for key in IDENTIFIERS:
        benchmark = benchmark.loc[~benchmark[key].isin(development[key].dropna())]
    if benchmark.label.nunique() != 2:
        raise ValueError("The benchmark must retain both classes after overlap removal.")
    if not development.allele_frequency.notna().any():
        raise ValueError("No measured allele frequencies in development data.")

    design, internal_test = grouped_split(development, 5, RANDOM_STATE)
    train, calibration = grouped_split(design, 4, RANDOM_STATE + 1)
    candidates = {
        "LogisticRegression": LogisticRegression(max_iter=2000, random_state=RANDOM_STATE),
        "RandomForest": RandomForestClassifier(n_estimators=200, random_state=RANDOM_STATE, n_jobs=2),
        "GradientBoosting": GradientBoostingClassifier(random_state=RANDOM_STATE),
    }
    cv = StratifiedGroupKFold(n_splits=min(5, train.gene.nunique()), shuffle=True, random_state=RANDOM_STATE)
    splits = [
        (a, b) for a, b in cv.split(train, train.label, train.gene)
        if train.label.iloc[a].nunique() == train.label.iloc[b].nunique() == 2
    ]
    if len(splits) < 2:
        raise ValueError("Insufficient two-class gene-grouped model-selection folds.")
    comparison = {}
    for name, estimator in candidates.items():
        pipe = Pipeline([("preprocessor", build_preprocessor()), ("classifier", estimator)])
        scores = cross_val_score(pipe, train[ALL_FEATURES], train.label, cv=splits, scoring="roc_auc", error_score="raise")
        comparison[name] = {"cv_roc_auc_mean": float(scores.mean()), "cv_roc_auc_std": float(scores.std())}
    selected = max(comparison, key=lambda name: comparison[name]["cv_roc_auc_mean"])
    model = fit_calibrated(train, calibration, candidates[selected])
    internal_results = evaluate(model, internal_test)
    external_results = evaluate(model, benchmark)
    raw_model = Pipeline([
        ("preprocessor", model.named_steps["preprocessor"]),
        ("classifier", candidates[selected]),
    ])
    internal_raw = evaluate(raw_model, internal_test)["test_metrics"]
    external_raw = evaluate(raw_model, benchmark)["test_metrics"]
    ablations = {}
    for name, features in {
        "without_in_silico": ["allele_frequency", "consequence"],
        "without_frequency": [feature for feature in ALL_FEATURES if feature != "allele_frequency"],
    }.items():
        ablated = fit_calibrated(train, calibration, LogisticRegression(max_iter=2000), features)
        ablations[name] = {
            "internal": evaluate(ablated, internal_test, features)["test_metrics"],
            "benchmark": evaluate(ablated, benchmark, features)["test_metrics"],
        }
    # An all-feature logistic reference separates feature ablations from model-family changes.
    reference = fit_calibrated(train, calibration, LogisticRegression(max_iter=2000))
    ablations["all_features_logistic_reference"] = {
        "internal": evaluate(reference, internal_test)["test_metrics"],
        "benchmark": evaluate(reference, benchmark)["test_metrics"],
    }

    background = train[ALL_FEATURES].sample(min(16, len(train)), random_state=RANDOM_STATE)
    sample = train[ALL_FEATURES].sample(min(48, len(train)), random_state=RANDOM_STATE + 1)
    explanation = [exact_shap(model, row, background)[1] for row in sample.to_dict("records")]
    importance = pd.DataFrame(explanation).abs().mean().sort_values(ascending=False)
    model.shap_background_ = background
    model.global_shap_ = [{"feature": feature, "importance": float(value)} for feature, value in importance.items()]

    metrics = {
        **internal_results,
        "selected_model": selected,
        "cv_comparison": comparison,
        "dataset_total_samples": len(development),
        "class_distribution": {str(k): int(v) for k, v in development.label.value_counts().items()},
        "train_samples": len(train),
        "calibration_samples": len(calibration),
        "test_samples": len(internal_test),
        "split_genes": {name: sorted(frame.gene.unique().tolist()) for name, frame in (
            ("training", train), ("calibration", calibration), ("internal_test", internal_test), ("benchmark", benchmark)
        )},
        "benchmark": external_results,
        "benchmark_overlap_removed": before_overlap - len(benchmark),
        "uncalibrated": {"internal": internal_raw, "benchmark": external_raw},
        "ablations": ablations,
        "development_frequency_by_label": {str(k): {"observed": int(group.allele_frequency.notna().sum()), "total": len(group)}
                                           for k, group in development.groupby("label")},
    }
    metadata = {
        "model_version": "2.0.0",
        "selected_model": selected,
        "trained_at_utc": datetime.now(timezone.utc).isoformat(),
        "random_state": RANDOM_STATE,
        "features": ALL_FEATURES,
        "frequency_source": "MyVariant.info gnomad_exome.af.af, then gnomad_genome.af.af",
        "calibration": "Sigmoid calibration on a separate gene-disjoint ClinVar development partition",
        "validation": "Gene- and identity-disjoint MyVariant/ClinVar benchmark with shared upstream label provenance",
        "cohort_sha256": {name: hashlib.sha256(Path(path).read_bytes()).hexdigest() for name, path in (
            ("development", dataset_path), ("benchmark", benchmark_path)
        )},
        "limitations": (
            "Educational ClinVar agreement benchmark. Upstream predictor and label evidence can overlap. "
            "Calibrated scores apply to the sampled cohort and do not estimate personal disease risk."
        ),
    }
    for filename in (model_path, metrics_path, metadata_path):
        Path(filename).parent.mkdir(parents=True, exist_ok=True)
    joblib.dump(model, model_path)
    metadata["model_sha256"] = hashlib.sha256(Path(model_path).read_bytes()).hexdigest()
    for filename, payload in ((metrics_path, metrics), (metadata_path, metadata)):
        Path(filename).write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"Selected {selected}. Internal metrics: {internal_results['test_metrics']}")
    print(f"Separately queried benchmark metrics: {external_results['test_metrics']}")
    return metrics


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--development", default="data/training_variants_v2.csv")
    parser.add_argument("--benchmark", default="data/benchmark_variants_v2.csv")
    args = parser.parse_args()
    train_and_evaluate(args.development, benchmark_path=args.benchmark)
