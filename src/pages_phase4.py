"""
Phase 4 Streamlit page renderers for GeneRisk AI:
- Upgraded Dashboard with dynamic DB & model metrics
- Reports page with PDF generation, preview, and history search
- Model Information & Transparency page
- About & Help page
"""

import sqlite3

import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st
from fpdf.errors import FPDFException

from src.explainability import get_global_feature_importance, plot_feature_importance
from src.pdf_report import generate_pdf_report
from src.risk_interpreter import interpret_genetic_evidence
from src.workspace_ui import navigate


def render_dashboard_v2(db, ml_classifier, use_real_api: bool) -> None:
    st.html("""
<div class="research-hero">
    <h1>Genomic Research Dashboard</h1>
    <p>Explore human variants, review genetic evidence, and follow inheritance in synthetic families.</p>
</div>
""")
    actions = (
        ("Explore a variant", "Genetic Explorer & ML Analysis", "primary"),
        ("Analyze a batch", "Batch Variant Workspace", "secondary"),
        ("Open reports", "Reports", "secondary"),
    )
    for column, (label, destination, style) in zip(st.columns(3), actions):
        column.button(label, type=style, width="stretch", on_click=navigate, args=(destination,))

    patients = db.list_patients()
    analyses = db.list_variant_analyses()
    ml_preds = db.list_ml_predictions()
    reports = db.list_reports()
    history = db.list_analysis_history()
    active_id = st.session_state.get("active_patient_id")
    active = db.get_patient(active_id) if active_id else None
    metrics = ml_classifier.metrics
    test_auc = metrics.get("test_metrics", {}).get("roc_auc")

    st.subheader("Workspace overview")
    status, patient = st.columns(2)
    status.caption("Variant explorer mode")
    status.write("Live public annotations" if use_real_api else "Bundled offline examples")
    patient.caption("Active synthetic patient")
    patient.write(active["display_name"] if active else "Select a patient in Patient Profile")

    c1, c2, c3, c4 = st.columns(4)
    c1.metric("Synthetic patients", len(patients))
    c2.metric("Variant analyses", len(analyses) + len(ml_preds))
    c3.metric("Generated reports", len(reports))
    c4.metric(
        "Internal test ROC-AUC", f"{test_auc:.3f}" if test_auc is not None else "Unavailable",
        help="Measured on the internal gene-disjoint ClinVar holdout.",
    )

    st.subheader("Model benchmark")
    st.caption(f"Training set: {metrics.get('train_samples', 'Unavailable')} variants. Educational evaluation against reported labels.")
    left, right = st.columns(2)
    with left.container(border=True):
        st.markdown("**Development cohort**")
        distribution = metrics.get("class_distribution") or {}
        if distribution:
            frame = pd.DataFrame([
                {"Class": "Benign class" if key == "0" else "Pathogenic class", "Variants": count}
                for key, count in distribution.items()
            ])
            figure = px.bar(frame, x="Variants", y="Class", color="Class", text_auto=True, orientation="h",
                            color_discrete_sequence=["#177A75", "#416A9A"])
            figure.update_layout(showlegend=False, height=255, margin={"l": 0, "r": 12, "t": 10, "b": 0},
                                 yaxis_title=None)
            st.plotly_chart(figure, width="stretch", config={"displaylogo": False})
        else:
            st.info("Cohort counts are unavailable.")
    with right.container(border=True):
        st.markdown("**Cross-validation by model**")
        comparison = metrics.get("cv_comparison") or {}
        if comparison:
            frame = pd.DataFrame([
                {"Model": name, "Mean ROC-AUC": record["cv_roc_auc_mean"]}
                for name, record in comparison.items()
            ]).sort_values("Mean ROC-AUC")
            figure = px.bar(frame, x="Mean ROC-AUC", y="Model", text_auto=".3f", orientation="h")
            figure.update_traces(marker_color="#416A9A")
            figure.update_xaxes(range=[0, 1.08])
            figure.update_layout(height=255, margin={"l": 0, "r": 12, "t": 10, "b": 0},
                                 yaxis_title=None)
            st.plotly_chart(figure, width="stretch", config={"displaylogo": False})
        else:
            st.info("Cross-validation results are unavailable.")

    st.subheader("Recent analysis")
    if history:
        columns = {"variant_id": "Variant", "patient_id": "Patient ID", "ml_prediction": "ML result", "created_at": "Saved"}
        st.dataframe(pd.DataFrame(history[:5])[list(columns)].rename(columns=columns), hide_index=True, width="stretch")
    else:
        st.caption("Saved interpretations from Genetic Risk Interpretation will appear here.")
    st.button("View analysis history", on_click=navigate, args=("Analysis History",))


def render_reports_page(db) -> None:
    st.title("Research reports")
    st.write("Export a PDF for a synthetic patient using saved family records and the latest analysis in this session.")

    patients = db.list_patients()
    if not patients:
        st.warning("Create a synthetic patient before generating a report.")
        st.button("Open Patient Profile", on_click=navigate, args=("Patient Profile",))
        return

    patient_by_id = {patient["id"]: patient for patient in patients}
    patient_ids = list(patient_by_id)
    active_id = st.session_state.get("active_patient_id")
    patient_id = st.selectbox(
        "Synthetic patient", patient_ids,
        index=patient_ids.index(active_id) if active_id in patient_by_id else 0,
        format_func=lambda identity: f"{patient_by_id[identity]['patient_code']} - {patient_by_id[identity]['display_name']}",
    )
    patient = patient_by_id[patient_id]
    family_history = db.get_family_history(patient_id)
    pedigree = db.get_pedigree(patient_id)
    variant_data = st.session_state.get("last_variant_data")
    ml_result = st.session_state.get("last_ml_result")
    inheritance = st.session_state.get("last_mendelian_result")
    risk_summary = interpret_genetic_evidence(variant_data, ml_result, family_history, inheritance)
    explanation = st.session_state.get("last_ml_explanation") or {}
    if explanation.get("variant") != variant_data or explanation.get("model_version") != (ml_result or {}).get("model_version"):
        explanation = {}

    with st.container(border=True):
        st.markdown("**Report contents**")
        left, right = st.columns(2)
        left.write(f"Session variant: {(variant_data or {}).get('variant_id') or 'None analyzed'}")
        left.write(f"Family records: {len(family_history)}")
        left.write(f"Saved pedigree: {'Included' if pedigree else 'Unavailable'}")
        right.write(f"Session ML result: {(ml_result or {}).get('predicted_label') or 'Unavailable'}")
        right.write(f"Local model explanation: {'Included' if explanation.get('contributions') else 'Unavailable'}")
        right.write(f"Session inheritance calculation: {'Included' if (inheritance or {}).get('status') == 'ok' else 'Unavailable'}")

    report_title = st.text_input("Report title", value=f"Genomic evidence report - {patient['patient_code']}", max_chars=120)
    if st.button("Generate PDF report", type="primary"):
        if not report_title.strip():
            st.warning("Enter a title for the report.")
        else:
            try:
                with st.spinner("Assembling the PDF report..."):
                    pdf_bytes = generate_pdf_report(
                        patient=patient, family_history=family_history, variant_data=variant_data,
                        ml_result=ml_result, mendelian_result=inheritance, risk_summary=risk_summary,
                        report_title=report_title.strip(), pedigree=pedigree,
                        contributions=explanation.get("contributions"), uses_shap=explanation.get("uses_shap", False),
                    )
                    db.create_report(
                        patient_id=patient_id, report_title=report_title.strip(), report_format="PDF",
                        summary_text=f"Variant: {(variant_data or {}).get('variant_id') or 'Unavailable'}",
                    )
            except (FPDFException, OSError, ValueError, sqlite3.Error):
                st.error("The PDF could not be generated and saved. Review the report inputs or select an available synthetic patient and retry.")
            else:
                st.session_state["last_pdf_bytes"] = pdf_bytes
                st.session_state["last_pdf_patient_id"] = patient_id
                st.session_state["last_pdf_name"] = f"{patient['patient_code']}_generisk_report.pdf"
                st.success("Report ready to download.")

    if st.session_state.get("last_pdf_patient_id") == patient_id and "last_pdf_bytes" in st.session_state:
        st.download_button(
            label="Download PDF report", data=st.session_state["last_pdf_bytes"],
            file_name=st.session_state["last_pdf_name"], mime="application/pdf", on_click="ignore",
        )

    st.subheader("Report history")
    search = st.text_input("Filter by report title")
    reports = db.list_reports()
    if not reports:
        st.caption("Generated reports will appear here.")
        return
    frame = pd.DataFrame(reports)
    if search.strip():
        frame = frame[frame["report_title"].str.contains(search.strip(), case=False, na=False, regex=False)]
    if frame.empty:
        st.info("No report titles match this filter.")
    else:
        columns = {"report_title": "Report", "patient_id": "Patient ID", "report_format": "Format",
                   "summary_text": "Variant summary", "created_at": "Generated"}
        st.dataframe(frame[list(columns)].rename(columns=columns), hide_index=True, width="stretch")


def render_model_info(ml_classifier) -> None:
    st.title("🧠 Machine Learning Model Information & Transparency")
    meta = ml_classifier.metadata
    metrics = ml_classifier.metrics

    st.write(meta.get("limitations", ""))
    st.caption("Positive class: pathogenic or likely pathogenic. Classification threshold: 0.50.")
    c1, c2, c3 = st.columns(3)
    c1.metric("Selected model", meta.get("selected_model", "Unavailable"))
    c2.metric("Training variants", metrics.get("train_samples", "Unavailable"))
    c3.metric("Calibration variants", metrics.get("calibration_samples", "Unavailable"))
    if meta.get("calibration"):
        st.caption(meta["calibration"])

    cohorts = {"Internal gene holdout": metrics}
    if metrics.get("benchmark"):
        cohorts["Separately queried ClinVar genes"] = metrics["benchmark"]
    choice = st.selectbox("Evaluation cohort", list(cohorts))
    cohort = cohorts[choice]
    if choice == "Separately queried ClinVar genes":
        st.caption("Genes and variant identifiers were excluded from development. Both cohorts use ClinVar labels.")
    if cohort.get("samples"):
        st.caption(f"{cohort['samples']} variants across {cohort['genes']} genes")

    metric_values = cohort.get("test_metrics", {})
    labels = {
        "accuracy": "Accuracy", "precision": "Precision", "recall": "Recall",
        "f1_score": "F1-score", "roc_auc": "ROC-AUC",
    }
    available = [(labels[key], metric_values[key]) for key in labels if key in metric_values]
    if available:
        for column, (label, value) in zip(st.columns(len(available)), available):
            column.metric(label, f"{value:.3f}")

    left, right = st.columns(2)
    cm = cohort.get("confusion_matrix")
    if cm:
        fig = px.imshow(
            cm, text_auto=True, color_continuous_scale="Teal",
            x=["Predicted benign", "Predicted pathogenic"],
            y=["Actual benign", "Actual pathogenic"], title="Confusion matrix",
        )
        fig.update_layout(height=360)
        left.plotly_chart(fig, width="stretch")
    roc = cohort.get("roc_curve")
    if roc:
        right.plotly_chart(
            _evaluation_curve(roc["fpr"], roc["tpr"], "ROC curve", "False-positive rate", "True-positive rate"),
            width="stretch",
        )

    reliability = cohort.get("reliability_curve")
    if reliability:
        entries = metrics.get("uncalibrated", {})
        raw = entries.get("internal" if choice == "Internal gene holdout" else "benchmark")
        if raw:
            st.caption(
                f"Brier score {metric_values['brier_score']:.4f} after calibration and {raw['brier_score']:.4f} before. "
                "Lower is better."
            )
        st.plotly_chart(
            _evaluation_curve(
                reliability["mean_probability"], reliability["observed_fraction"],
                "Calibration reliability", "Mean predicted probability", "Observed positive fraction",
            ),
            width="stretch",
        )

    if metrics.get("ablations"):
        st.subheader("Predictor circularity analysis")
        st.caption("These comparisons remove feature families while holding the partitions and model family fixed.")
        st.dataframe(pd.DataFrame([
            {"Features": name.replace("_", " "), "Internal ROC-AUC": result["internal"]["roc_auc"],
             "Benchmark ROC-AUC": result["benchmark"]["roc_auc"]}
            for name, result in metrics["ablations"].items()
        ]), hide_index=True, width="stretch")

    functional = ml_classifier.functional_validation
    if functional:
        st.subheader("Independent functional assay")
        st.metric("Spearman correlation with loss of abundance", f"{functional['spearman_rho']:.3f}")
        st.caption(
            f"{functional['gene']} · {functional['matched_protein_substitutions']} protein substitutions. "
            f"{functional['note']}"
        )

    global_imp = get_global_feature_importance(ml_classifier.pipeline)
    if global_imp:
        uses_shap = hasattr(ml_classifier.pipeline, "shap_background_")
        title = "Mean absolute SHAP on training examples" if uses_shap else "Global feature importance"
        st.plotly_chart(plot_feature_importance(global_imp, title), width="stretch")


def _evaluation_curve(x, y, title, x_label, y_label):
    fig = go.Figure()
    fig.add_scatter(x=x, y=y, mode="lines+markers", name="Model")
    fig.add_scatter(x=[0, 1], y=[0, 1], mode="lines", line={"dash": "dash"}, name="Reference")
    fig.update_layout(title=title, xaxis_title=x_label, yaxis_title=y_label, height=360)
    fig.update_xaxes(range=[0, 1])
    fig.update_yaxes(range=[0, 1])
    return fig


def render_about_help() -> None:
    st.title("ℹ️ About & Help — GeneRisk AI")
    st.markdown(
        """
        ### Project Overview
        **GeneRisk AI** extends *Genetic Data Explorer* into an educational bioinformatics and
        AI/ML prototype for exploring human genetic variants, in-silico pathogenicity scores,
        Mendelian inheritance, and explainable variant classification.

        ### Key Capabilities
        - **Genetic Explorer**: Live queries to FAVOR, MyVariant.info (ClinVar), and Ensembl REST APIs, plus Offline Demonstration Mode.
        - **ML & Explainable AI**: `LogisticRegression` pipeline with calibrated probabilities, a gene-disjoint benchmark, and global and local SHAP explanations.
        - **Clinical Context (Synthetic)**: SQLite-backed synthetic patient profiles, family history pedigree, Mendelian calculator, and PDF reports.

        ### Attribution & References
        - Original repository: `dingonewen/genetic_data_explorer` (see `ATTRIBUTION.md`).
        - Public APIs: FAVOR (`api.genohub.org`), MyVariant.info / ClinVar (`myvariant.info`), Ensembl (`rest.ensembl.org`).

        ### Educational Disclaimer
        This software is an **educational research prototype**, not a clinically validated diagnostic
        or personal disease-risk prediction system.
        """
    )
