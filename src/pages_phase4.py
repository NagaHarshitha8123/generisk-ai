"""
Phase 4 Streamlit page renderers for GeneRisk AI:
- Upgraded Dashboard with dynamic DB & model metrics
- Reports page with PDF generation, preview, and history search
- Model Information & Transparency page
- About & Help page
"""

import os
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st

from src.explainability import get_global_feature_importance, plot_feature_importance
from src.pdf_report import generate_pdf_report
from src.risk_interpreter import interpret_genetic_evidence


def render_dashboard_v2(db, ml_classifier, use_real_api: bool) -> None:
    st.title("Research dashboard")
    st.caption("Educational prototype. For research and demonstration only.")
    st.write(
        "Open **Genetic Explorer & ML Analysis** to look up a variant, or choose "
        "**Patient Profile** to work with a synthetic patient."
    )

    patients = db.list_patients()
    analyses = db.list_variant_analyses()
    ml_preds = db.list_ml_predictions()
    reports = db.list_reports()
    history = db.list_analysis_history()

    metrics = ml_classifier.metrics
    test_m = metrics.get("test_metrics", {})

    st.subheader("Workspace activity")
    c1, c2, c3 = st.columns(3)
    c1.metric("Synthetic Patients", len(patients))
    c2.metric("Variant Analyses", len(analyses) + len(ml_preds))
    c3.metric("Generated Reports", len(reports))
    st.subheader("Model benchmark")
    training, auc = st.columns(2)
    training.metric("Training variants", metrics.get("dataset_total_samples", 0))
    auc.metric(
        "Test ROC-AUC",
        f"{test_m.get('roc_auc', 0.0):.4f}",
        help="Measures how well the model ranks pathogenic variants above benign variants in the test set.",
    )

    st.divider()
    col_left, col_right = st.columns(2)

    with col_left:
        st.markdown("#### Dataset Class Distribution")
        dist = metrics.get("class_distribution", {})
        if dist:
            df_dist = pd.DataFrame({
                "Class": ["Benign / Likely Benign (0)" if k == "0" else "Pathogenic / Likely Pathogenic (1)" for k in dist.keys()],
                "Count": list(dist.values()),
            })
            fig_dist = px.bar(df_dist, x="Class", y="Count", color="Class", color_discrete_sequence=["#0D7377", "#0F2744"])
            fig_dist.update_layout(showlegend=False, height=300)
            st.plotly_chart(fig_dist, use_container_width=True)

    with col_right:
        st.markdown("#### Model Cross-Validation Comparison (ROC-AUC)")
        cv_comp = metrics.get("cv_comparison", {})
        if cv_comp:
            df_cv = pd.DataFrame([
                {"Model": m, "CV ROC-AUC": v["cv_roc_auc_mean"]}
                for m, v in cv_comp.items()
            ])
            fig_cv = px.bar(df_cv, x="Model", y="CV ROC-AUC", color="Model", color_discrete_sequence=["#0F2744", "#0D7377", "#14A098"])
            fig_cv.update_layout(showlegend=False, yaxis=dict(range=[0.8, 1.02]), height=300)
            st.plotly_chart(fig_cv, use_container_width=True)

    st.markdown("#### System Status & Recent Activity")
    s1, s2 = st.columns(2)
    s1.info(f"**Data Mode:** {'Live Public APIs (FAVOR / MyVariant / Ensembl)' if use_real_api else 'Offline Demonstration Mode'}")
    active_id = st.session_state.get("active_patient_id")
    active_p = db.get_patient(active_id) if active_id else None
    s2.info(f"**Active Synthetic Patient:** {active_p['display_name'] if active_p else 'None selected'}")

    if history:
        st.markdown("#### Recent Analysis History")
        st.dataframe(pd.DataFrame(history[:5])[["id", "patient_id", "variant_id", "ml_prediction", "created_at"]], use_container_width=True)
    else:
        st.caption("No saved analysis interpretations yet. Run an analysis in **Genetic Explorer** and save it in **Genetic Risk Interpretation**.")


def render_reports_page(db) -> None:
    st.title("📄 Downloadable PDF Reports")
    st.caption("Generate structured educational genetic analysis reports for synthetic demonstration patients.")

    patients = db.list_patients()
    if not patients:
        st.warning("No synthetic patients found. Please create one in **Patient Profile**.")
        return

    p_map = {f"{p['patient_code']} — {p['display_name']}": p for p in patients}
    sel_label = st.selectbox("Select Synthetic Patient", list(p_map.keys()))
    patient = p_map[sel_label]
    fh = db.get_family_history(patient["id"])

    variant_data = st.session_state.get("last_variant_data")
    ml_res = st.session_state.get("last_ml_result")
    mendelian_res = st.session_state.get("last_mendelian_result")
    risk_summary = interpret_genetic_evidence(variant_data, ml_res, fh, mendelian_res)

    with st.expander("Preview Report Contents", expanded=True):
        st.write(f"**Patient:** {patient['display_name']} (`{patient['patient_code']}`)")
        st.write(f"**Family History Records:** {len(fh)}")
        st.write(f"**Variant:** {variant_data.get('variant_id') if variant_data else 'None analyzed in session'}")
        st.write(f"**ML Classification:** {ml_res.get('predicted_label') if ml_res else 'Not available'}")

    report_title = st.text_input("Report Title", value=f"GeneRisk AI Report - {patient['patient_code']}")
    if st.button("Generate PDF Report"):
        pdf_bytes = generate_pdf_report(
            patient=patient,
            family_history=fh,
            variant_data=variant_data,
            ml_result=ml_res,
            mendelian_result=mendelian_res,
            risk_summary=risk_summary if risk_summary.get("status") == "ok" else None,
        )
        db.create_report(
            patient_id=patient["id"],
            report_title=report_title,
            report_format="PDF",
            summary_text=f"Variant: {variant_data.get('variant_id') if variant_data else 'N/A'}",
        )
        st.session_state["last_pdf_bytes"] = pdf_bytes
        st.session_state["last_pdf_name"] = f"{patient['patient_code']}_generisk_report.pdf"
        st.success("PDF report generated and logged to SQLite.")

    if "last_pdf_bytes" in st.session_state:
        st.download_button(
            label="⬇️ Download PDF Report",
            data=st.session_state["last_pdf_bytes"],
            file_name=st.session_state["last_pdf_name"],
            mime="application/pdf",
        )

    st.markdown("### Previously Generated Reports")
    reports = db.list_reports()
    search_q = st.text_input("Search / Filter Reports by Title", value="")
    if reports:
        df_rep = pd.DataFrame(reports)
        if search_q:
            df_rep = df_rep[df_rep["report_title"].str.contains(search_q, case=False, na=False)]
        st.dataframe(df_rep, use_container_width=True)
    else:
        st.caption("No reports generated yet.")


def render_model_info(ml_classifier) -> None:
    st.title("🧠 Machine Learning Model Information & Transparency")
    meta = ml_classifier.metadata
    metrics = ml_classifier.metrics

    st.warning(
        "**Benchmark vs. Clinical Accuracy:** Reported evaluation metrics reflect agreement with "
        "ClinVar-annotated computational features on a held-out test set. Because in-silico predictors "
        "(CADD, PolyPhen2, SIFT) share calibration overlap with ClinVar (predictor–label circularity), "
        "these metrics must **not** be interpreted as clinical diagnostic accuracy."
    )

    c1, c2, c3 = st.columns(3)
    c1.metric("Selected Model", meta.get("selected_model", "N/A"))
    c2.metric("Train / Test Split", f"{metrics.get('train_samples')} / {metrics.get('test_samples')}")
    c3.metric("Test Accuracy (Benchmark)", f"{metrics.get('test_metrics', {}).get('accuracy', 0.0):.4f}")

    st.markdown("#### Feature Note")
    st.info(
        "`allele_frequency` (`dbnsfp.gnomad_exomes.af`) was entirely missing in the MyVariant.info "
        "training query and was automatically skipped by `SimpleImputer` during training. Active "
        "features: `cadd_phred`, `polyphen2_hdiv`, `polyphen2_hvar`, `sift_score`, `consequence`."
    )

    st.markdown("#### Confusion Matrix (Held-Out Test Set)")
    cm = metrics.get("confusion_matrix")
    if cm:
        fig_cm = px.imshow(
            cm,
            text_auto=True,
            x=["Predicted Benign (0)", "Predicted Pathogenic (1)"],
            y=["Actual Benign (0)", "Actual Pathogenic (1)"],
            color_continuous_scale="Teal",
        )
        fig_cm.update_layout(height=340)
        st.plotly_chart(fig_cm, use_container_width=True)

    global_imp = get_global_feature_importance(ml_classifier.pipeline)
    if global_imp:
        st.plotly_chart(
            plot_feature_importance(global_imp, "Global Feature Importance (Top 10)", "importance"),
            use_container_width=True,
        )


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
        - **ML & Explainable AI**: `LogisticRegression` pipeline trained on 1,800 ClinVar-labelled variants with global and local feature explanations.
        - **Clinical Context (Synthetic)**: SQLite-backed synthetic patient profiles, family history pedigree, Mendelian calculator, and PDF reports.

        ### Attribution & References
        - Original repository: `dingonewen/genetic_data_explorer` (see `ATTRIBUTION.md`).
        - Public APIs: FAVOR (`api.genohub.org`), MyVariant.info / ClinVar (`myvariant.info`), Ensembl (`rest.ensembl.org`).

        ### Educational Disclaimer
        This software is an **educational research prototype**, not a clinically validated diagnostic
        or personal disease-risk prediction system.
        """
    )
