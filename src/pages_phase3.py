"""
Phase 3 Streamlit page renderers for GeneRisk AI (educational prototype).

Provides Patient Profile, Family History (with Plotly pedigree),
Mendelian Inheritance Calculator, Genetic Risk Interpretation, and Analysis History.
"""

import sqlite3

import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from src.mendelian import (
    EDUCATIONAL_EXAMPLES,
    INHERITANCE_MODES,
    calculate_mendelian_inheritance,
)
from src.risk_interpreter import interpret_genetic_evidence
from src.pedigree import GENOTYPES, SEXES, STATUSES, normalize_pedigree, pedigree_template, plot_pedigree, summarize_pedigree


def render_patient_profile(db) -> None:
    st.title("👤 Synthetic Patient Profile Management")
    st.caption("Synthetic demonstration records are stored in local SQLite.")

    patients = db.list_patients()
    if patients:
        options = {p["id"]: f"{p['patient_code']} — {p['display_name']}" for p in patients}
        patient_ids = list(options)
        active_id = st.session_state.get("active_patient_id")
        created_id = st.session_state.pop("new_patient_id", None)
        if created_id in options:
            st.session_state["patient_profile_selector"] = created_id
        elif st.session_state.get("patient_profile_selector") not in options:
            st.session_state.pop("patient_profile_selector", None)
        selected_id = st.selectbox(
            "Select Active Synthetic Patient",
            patient_ids,
            index=patient_ids.index(active_id) if active_id in options else 0,
            key="patient_profile_selector",
            format_func=options.__getitem__,
        )
        st.session_state["active_patient_id"] = selected_id
        patient = db.get_patient(selected_id)

        with st.expander("View / Update Selected Patient", expanded=True):
            with st.form(f"update_patient_form_{selected_id}"):
                name = st.text_input("Synthetic Name", value=patient["display_name"])
                c1, c2 = st.columns(2)
                age = c1.number_input("Age", min_value=0, max_value=120, value=patient["age"] if patient["age"] is not None else 30)
                sex = c2.selectbox("Sex", ["Female", "Male", "Other"], index=["Female", "Male", "Other"].index(patient["sex"]) if patient.get("sex") in ("Female", "Male", "Other") else 0)
                med_hist = st.text_area("Relevant Medical History", value=patient.get("medical_history") or "")
                known_cond = st.text_area("Known Genetic Conditions", value=patient.get("known_conditions") or "")
                prev_tests = st.text_area("Previous Genetic Tests", value=patient.get("previous_genetic_tests") or "")
                col_u, col_d = st.columns(2)
                if col_u.form_submit_button("Update Patient"):
                    db.update_patient(
                        selected_id,
                        display_name=name,
                        age=age,
                        sex=sex,
                        medical_history=med_hist,
                        known_conditions=known_cond,
                        previous_genetic_tests=prev_tests,
                    )
                    st.success("Synthetic patient updated.")
                    st.rerun()
                if col_d.form_submit_button("Delete Patient"):
                    db.delete_patient(selected_id)
                    st.session_state.pop("active_patient_id", None)
                    st.success("Synthetic patient deleted.")
                    st.rerun()

    st.markdown("### Create New Synthetic Patient")
    with st.form("create_patient_form"):
        next_num = len(patients) + 1
        new_name = st.text_input("Synthetic Name", value=f"Synthetic Patient {next_num} (Demo)")
        c1, c2 = st.columns(2)
        new_age = c1.number_input("Age", min_value=0, max_value=120, value=35)
        new_sex = c2.selectbox("Sex", ["Female", "Male", "Other"])
        new_med = st.text_area("Relevant Medical History", value="")
        new_cond = st.text_area("Known Genetic Conditions", value="")
        new_tests = st.text_area("Previous Genetic Tests", value="")
        if st.form_submit_button("Create Synthetic Patient"):
            pid = db.create_patient(
                patient_code=None,
                display_name=new_name,
                age=new_age,
                sex=new_sex,
                medical_history=new_med,
                known_conditions=new_cond,
                previous_genetic_tests=new_tests,
            )
            st.session_state["active_patient_id"] = pid
            st.session_state["new_patient_id"] = pid
            st.success("Synthetic patient created.")
            st.rerun()


def render_family_history(db) -> None:
    st.title("🌳 Family Medical History & Pedigree")
    patient_id = st.session_state.get("active_patient_id")
    if not patient_id or not db.get_patient(patient_id):
        patients = db.list_patients()
        if patients:
            patient_id = patients[0]["id"]
            st.session_state["active_patient_id"] = patient_id
        else:
            st.warning("Please create a synthetic patient first.")
            return

    patient = db.get_patient(patient_id)
    st.caption(f"Active Synthetic Patient: **{patient['display_name']}** (`{patient['patient_code']}`)")
    st.info("Note: Carrier status and genotypes are **never** inferred from family history alone.")

    with st.form("add_fh_form"):
        c1, c2, c3 = st.columns(3)
        rel = c1.selectbox("Relative", ["Mother", "Father", "Sibling", "Grandparent", "Child", "Other"])
        cond = c2.text_input("Inherited Condition", value="Breast cancer")
        status = c3.selectbox("Status", ["Affected", "Unaffected", "Unknown"])
        c4, c5, c6 = st.columns(3)
        age_diag = c4.number_input("Age at Diagnosis (0 = unknown)", min_value=0, max_value=120, value=0)
        carrier = c5.selectbox("Known Carrier Status", ["Unknown", "Carrier", "Non-carrier"])
        geno = c6.text_input("Known Genotype (optional)", value="")
        if st.form_submit_button("Add Family Record"):
            db.add_family_history(
                patient_id=patient_id,
                relative_type=rel,
                condition_name=cond,
                affected_status=status,
                age_at_onset=age_diag if age_diag > 0 else None,
                carrier_status=carrier,
                known_genotype=geno or None,
            )
            st.success("Family history record added.")
            st.rerun()

    records = db.get_family_history(patient_id)
    if records:
        st.dataframe(pd.DataFrame(records)[["id", "relative_type", "condition_name", "affected_status", "age_at_onset", "carrier_status", "known_genotype"]], width="stretch")

        # Interactive Plotly Pedigree-style Network
        fig = go.Figure()
        nodes_x, nodes_y, labels, colors = [0], [0], [f"Proband\n({patient['patient_code']})"], ["#61afef"]
        for i, r in enumerate(records):
            angle_x = (i - (len(records) - 1) / 2.0) * 1.5
            y_pos = 1.0 if r["relative_type"] in ("Mother", "Father") else (2.0 if r["relative_type"] == "Grandparent" else (-1.0 if r["relative_type"] == "Child" else 0.0))
            if r["relative_type"] == "Sibling":
                angle_x = (i + 1) * 1.5
            nodes_x.append(angle_x)
            nodes_y.append(y_pos)
            labels.append(f"{r['relative_type']}\n{r['condition_name']}\n({r['affected_status']})")
            colors.append("#e06c75" if r["affected_status"] == "Affected" else ("#e5c07b" if r["carrier_status"] == "Carrier" else "#98c379"))
            fig.add_trace(go.Scatter(x=[0, angle_x], y=[0, y_pos], mode="lines", line=dict(color="#888", width=1), showlegend=False, hoverinfo="skip"))

        fig.add_trace(go.Scatter(
            x=nodes_x, y=nodes_y, mode="markers+text", text=labels, textposition="top center",
            marker=dict(size=22, color=colors), showlegend=False,
        ))
        fig.update_layout(title="Family history overview", xaxis=dict(visible=False), yaxis=dict(visible=False), height=380)
        st.plotly_chart(fig, width="stretch")

    _render_linked_pedigree(db, patient_id)


def _render_linked_pedigree(db, patient_id):
    st.subheader("Three-generation pedigree")
    st.caption(
        "Use synthetic names and explicit parent IDs. The numbered template is editable. "
        "Use the same condition and variant across relatives."
    )
    saved = db.get_pedigree(patient_id)
    pedigree = saved or {"family": pedigree_template(), "condition": "", "variant": ""}
    with st.form(f"linked_pedigree_{patient_id}"):
        condition = st.text_input("Condition tracked in this pedigree", value=pedigree["condition"], max_chars=80)
        variant = st.text_input("Autosomal variant tracked (optional)", value=pedigree["variant"], max_chars=80)
        draft = st.data_editor(
            pd.DataFrame(pedigree["family"]), num_rows="dynamic", hide_index=True, width="stretch",
            column_config={
                "Generation": st.column_config.NumberColumn(min_value=1, max_value=3, step=1, format="%d"),
                "Sex": st.column_config.SelectboxColumn(options=SEXES),
                "Affected": st.column_config.SelectboxColumn(options=STATUSES),
                "Genotype": st.column_config.SelectboxColumn(options=GENOTYPES),
            },
        )
        if st.form_submit_button("Save and analyze pedigree", type="primary"):
            try:
                family = normalize_pedigree(draft.astype(object).where(pd.notna(draft), None).to_dict("records"))
                if any(person["Affected"] != "Unknown" for person in family) and not condition.strip():
                    raise ValueError("Enter the condition before recording affected status.")
                if any(person["Genotype"] != "Unknown" for person in family) and not variant.strip():
                    raise ValueError("Enter the shared autosomal variant before recording a genotype.")
                pedigree = {"family": family, "condition": condition.strip(), "variant": variant.strip()}
                db.save_pedigree(patient_id, pedigree)
                st.success("Pedigree saved.")
            except ValueError as exc:
                st.error(str(exc))
                pedigree = saved or {"family": pedigree_template(), "condition": "", "variant": ""}
            except sqlite3.IntegrityError:
                st.error("The patient record is no longer available.")
                return

    if pedigree["condition"]:
        st.text(f"Condition tracked: {pedigree['condition']}")
    st.plotly_chart(plot_pedigree(pedigree["family"]), width="stretch")
    counts, checks = summarize_pedigree(pedigree["family"])
    for column, status in zip(st.columns(3), STATUSES):
        column.metric(f"{status} status" if status == "Unknown" else status, counts[status])
    if pedigree["variant"] and checks:
        st.subheader("Genotype consistency")
        st.text(f"Autosomal variant: {pedigree['variant']}")
        st.caption("Checks compare recorded genotypes for the selected variant when both parents and the child are known.")
        st.dataframe(pd.DataFrame(checks), hide_index=True, width="stretch")
    elif pedigree["variant"]:
        st.caption("A genotype consistency check requires known genotypes for the child and both parents.")
    st.caption("Use Inheritance Calculator for conditional probabilities under an explicit inheritance model.")


def render_inheritance_calculator() -> None:
    st.title("🧮 Mendelian Inheritance Calculator")
    ex_choice = st.selectbox("Load Educational Example (Optional)", ["Custom"] + list(EDUCATIONAL_EXAMPLES.keys()))

    if ex_choice != "Custom":
        ex = EDUCATIONAL_EXAMPLES[ex_choice]
        st.info(ex["note"])
        default_mode, default_p1, default_p2 = ex["mode"], ex["parent1"], ex["parent2"]
    else:
        default_mode, default_p1, default_p2 = "autosomal_recessive", "Aa", "Aa"

    mode = st.selectbox("Inheritance Mode", INHERITANCE_MODES, index=INHERITANCE_MODES.index(default_mode))
    if mode in ("autosomal_dominant", "autosomal_recessive"):
        opts = ["AA", "Aa", "aa", "Unknown"]
        p1 = st.selectbox("Parent 1 Genotype", opts, index=opts.index(default_p1) if default_p1 in opts else 1)
        p2 = st.selectbox("Parent 2 Genotype", opts, index=opts.index(default_p2) if default_p2 in opts else 1)
    else:
        m_opts = ["X^A X^A", "X^A X^a", "X^a X^a", "Unknown"]
        f_opts = ["X^A Y", "X^a Y", "Unknown"]
        p1 = st.selectbox("Mother Genotype", m_opts, index=m_opts.index(default_p1) if default_p1 in m_opts else 1)
        p2 = st.selectbox("Father Genotype", f_opts, index=f_opts.index(default_p2) if default_p2 in f_opts else 0)

    res = calculate_mendelian_inheritance(mode, p1, p2)
    st.session_state["last_mendelian_result"] = res

    if res["status"] != "ok":
        st.warning(res["reason"])
        return

    st.markdown("#### Punnett Square")
    df_punnett = pd.DataFrame(res["punnett_square"], index=res["parent1_gametes"], columns=res["parent2_gametes"])
    st.table(df_punnett)

    pheno = res["phenotype_probabilities"]
    c1, c2, c3 = st.columns(3)
    c1.metric("Affected (Conditional)", f"{pheno['affected_conditional']:.1%}")
    c2.metric("Carrier (Conditional)", f"{pheno['carrier_conditional']:.1%}")
    c3.metric("Unaffected (Conditional)", f"{pheno['unaffected_conditional']:.1%}")

    fig = go.Figure(go.Bar(
        x=list(res["genotype_probabilities"].keys()),
        y=[v * 100 for v in res["genotype_probabilities"].values()],
        marker_color="#61afef",
    ))
    fig.update_layout(title="Offspring Genotype Probabilities (%)", yaxis_title="Probability (%)", height=320)
    st.plotly_chart(fig, width="stretch")
    st.caption(res["limitations"])


def render_risk_interpretation(db) -> None:
    st.title("📋 Evidence-Based Genetic Risk Interpretation")
    st.warning(
        "**Educational Prototype:** This summary separates variant pathogenicity, ML class probability, "
        "and conditional Mendelian probability. It does **not** compute personal clinical disease risk."
    )

    patient_id = st.session_state.get("active_patient_id")
    fh = db.get_family_history(patient_id) if patient_id else []
    variant_data = st.session_state.get("last_variant_data")
    ml_res = st.session_state.get("last_ml_result")
    mendelian_res = st.session_state.get("last_mendelian_result")
    zygosity = st.selectbox("Known Variant Zygosity", ["Unknown", "Heterozygous", "Homozygous", "Hemizygous"])

    summary = interpret_genetic_evidence(
        variant_data=variant_data,
        ml_result=ml_res,
        family_history=fh,
        mendelian_result=mendelian_res,
        known_zygosity=zygosity,
    )

    if summary["status"] != "ok":
        st.info(summary["message"])
        return

    st.json(summary)
    if st.button("Save Interpretation to Analysis History"):
        db.log_analysis_history(
            patient_id=patient_id,
            variant_id=summary["variant_id"],
            ml_prediction=summary["ml_classification_summary"],
            family_assessment=summary["family_history_summary"],
            inheritance_calculation=summary["conditional_inheritance_summary"],
            evidence_interpretation=summary["individual_disease_risk"],
        )
        st.success("Saved to Analysis History.")


def render_analysis_history(db) -> None:
    st.title("🕒 Analysis History")
    rows = db.list_analysis_history()
    if not rows:
        st.info("No saved analysis history records yet.")
        return
    st.dataframe(pd.DataFrame(rows), width="stretch")
