import streamlit as st
import sys
import os
import re
import sqlite3

# Add project root to path
sys.path.insert(0, os.path.dirname(__file__))

from src.api_client import GeneticDataAPIClient
from src.database import GeneRiskDatabase
from src.offline_data import get_offline_variant, seed_synthetic_patients
from src.visualizations import (
    create_allele_frequency_chart,
    create_pathogenicity_chart,
    create_variant_impact_chart,
)
from src.ml_classifier import VariantMLClassifier, extract_features_from_combined
from src.explainability import (
    explain_individual_prediction,
    get_global_feature_importance,
    plot_feature_importance,
)
from src.pages_phase3 import (
    render_analysis_history,
    render_family_history,
    render_inheritance_calculator,
    render_patient_profile,
    render_risk_interpretation,
)
from src.pages_phase4 import (
    render_about_help,
    render_dashboard_v2,
    render_model_info,
    render_reports_page,
)
from src.pages_variant_workspace import render_variant_workspace
from src.pages_parent_child import render_parent_child_risk
from src.workspace_ui import NAVIGATION_KEY, configure_workspace_style, session_demo_enabled
import pandas as pd
import json

# Page configuration
st.set_page_config(
    page_title="GeneRisk AI — Genetic Data Explorer",
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="auto"
)

configure_workspace_style()


@st.cache_resource(show_spinner=False)
def get_api_client():
    return GeneticDataAPIClient()

client = get_api_client()

@st.cache_resource(show_spinner="Opening the local research workspace...")
def get_database(db_path):
    db_inst = GeneRiskDatabase(db_path)
    seed_synthetic_patients(db_inst)
    return db_inst

@st.cache_resource(show_spinner="Loading the variant classification model...")
def get_ml_classifier():
    return VariantMLClassifier()

session_demo = session_demo_enabled()
try:
    if session_demo:
        if "private_demo_database" not in st.session_state:
            db = GeneRiskDatabase(":memory:")
            seed_synthetic_patients(db)
            st.session_state["private_demo_database"] = db
        db = st.session_state["private_demo_database"]
    else:
        db = get_database(os.environ.get("GENERISK_DB_PATH"))
    ml_classifier = get_ml_classifier()
except (OSError, ValueError, sqlite3.Error):
    st.error("GeneRisk AI could not open its database or verified model artifact. Check the installation and model files.")
    st.stop()

st.sidebar.title("GeneRisk AI")
st.sidebar.caption("Educational use · Synthetic records only")

nav_page = st.sidebar.radio(
    "Navigation",
    [
        "Dashboard",
        "Genetic Explorer & ML Analysis",
        "Batch Variant Workspace",
        "Parent-to-Child Risk",
        "Patient Profile",
        "Family History",
        "Inheritance Calculator",
        "Genetic Risk Interpretation",
        "Reports",
        "Analysis History",
        "Model Information",
        "About & Help",
    ],
    key=NAVIGATION_KEY,
)

st.sidebar.divider()
if session_demo:
    use_real_api = False
    st.sidebar.info("Private demo session. Sample data is isolated and temporary.")
else:
    use_real_api = st.sidebar.checkbox(
        "Use Real API", value=True,
        help="Use public data sources for variant searches. Turn this off to explore local demo data.",
    )
st.sidebar.caption(
    "**Single-variant mode:** Live public APIs" if use_real_api else "**Single-variant mode:** Offline demo"
)

page_renderers = {
    "Dashboard": (render_dashboard_v2, (db, ml_classifier, use_real_api)),
    "Batch Variant Workspace": (render_variant_workspace, (ml_classifier, session_demo)),
    "Parent-to-Child Risk": (render_parent_child_risk, (ml_classifier, session_demo)),
    "Patient Profile": (render_patient_profile, (db,)),
    "Family History": (render_family_history, (db,)),
    "Inheritance Calculator": (render_inheritance_calculator, ()),
    "Genetic Risk Interpretation": (render_risk_interpretation, (db,)),
    "Reports": (render_reports_page, (db,)),
    "Analysis History": (render_analysis_history, (db,)),
    "Model Information": (render_model_info, (ml_classifier,)),
    "About & Help": (render_about_help, ()),
}
if nav_page in page_renderers:
    render, args = page_renderers[nav_page]
    render(*args)
    st.stop()

st.title("Genetic Data Explorer")
st.write("Look up a genetic variant or gene to see available annotations and analysis.")

with st.sidebar.expander("Data sources and coverage"):
    st.markdown("""
- [FAVOR API](https://docs.genohub.org/) (functional annotations and pathogenicity scores)
- [MyVariant.info](https://myvariant.info/) (clinical significance and disease associations)
- [Ensembl REST API](https://rest.ensembl.org/) (genomic coordinates and population frequencies)
""")
    sources_col, fields_col = st.columns(2)
    sources_col.metric("APIs", "3")
    fields_col.metric("Data fields", "200+")

previous_search = st.session_state.get("explorer_result")
if previous_search and "variant_search_query" not in st.session_state:
    st.session_state["variant_search_query"] = previous_search["query"]

with st.form("variant_search", border=True):
    variant_id = st.text_input(
        "Variant rsID or gene symbol",
        key="variant_search_query",
        placeholder="e.g. rs429358 or APOE",
    )
    search_button = st.form_submit_button("Search", type="primary")

def set_variant_search(query: str):
    st.session_state["variant_search_query"] = query
    if not query:
        st.session_state.pop("explorer_result", None)


with st.container(key="variant_examples"):
    st.caption("Try an example")
    examples = ("rs429358", "rs7412", "APOE", "BRCA1", "TP53")
    for column, example in zip(st.columns(len(examples)), examples):
        if column.button(example, width="stretch", on_click=set_variant_search, args=(example,)):
            variant_id = example
            search_button = True

st.button("Clear search", on_click=set_variant_search, args=("",))

if search_button and not variant_id.strip():
    st.warning("Enter a variant rsID or gene symbol, or choose an example above.")

# Cached API fetch function to avoid redundant requests
@st.cache_data(ttl=3600, max_entries=256, show_spinner=False)  # Cache for 1 hour
def fetch_variant_data_cached(variant_id: str):
    """Fetch variant data with caching to improve performance"""
    return client.get_combined_data(variant_id)

if search_button and variant_id.strip():
    st.session_state.pop("explorer_result", None)
    search_query = variant_id.strip()
    is_rsid = bool(re.fullmatch(r"rs[0-9]+", search_query, re.IGNORECASE))
    is_gene = bool(re.fullmatch(r"[A-Za-z][A-Za-z0-9_-]{0,39}", search_query))
    if not (is_rsid or is_gene) or len(search_query) > 40:
        st.warning("Enter an rsID such as rs429358 or a gene symbol such as APOE.")
        st.stop()

    if use_real_api:
        actual_rsid = search_query.lower() if is_rsid else None
        if not is_rsid:
            with st.spinner(f"Finding a representative variant for {search_query.upper()}..."):
                actual_rsid = client.query_gene_to_rsid(search_query)
            if not actual_rsid:
                st.error(f"Could not resolve {search_query.upper()} to a representative variant. Check the gene symbol or search by rsID.")
                st.stop()
        with st.spinner(f"Fetching data for {actual_rsid}..."):
            data = fetch_variant_data_cached(actual_rsid)
        if not data.get("success"):
            fetch_variant_data_cached.clear(actual_rsid)
        data_mode_label = "Live Public APIs (FAVOR / MyVariant.info / Ensembl)"
    else:
        data = get_offline_variant(search_query) or {"success": False}
        actual_rsid = data.get("variant_id", search_query)
        data_mode_label = "Offline demonstration"


    st.session_state["explorer_result"] = {
        "query": search_query, "rsid": actual_rsid, "is_rsid": is_rsid,
        "data": data, "mode": data_mode_label, "live": use_real_api,
    }

result = st.session_state.get("explorer_result")
if result and result["live"] == use_real_api:
    variant_id = result["query"]
    actual_rsid = result["rsid"]
    data = result["data"]
    data_mode_label = result["mode"]
    display_title = actual_rsid if result["is_rsid"] else f"{variant_id.upper()} ({actual_rsid})"
    st.subheader(f"Results for {display_title}")
    if not use_real_api and data.get("success"):
        st.info("Showing a local reference record. Missing scores are marked as unavailable.")

    if use_real_api:
        # Show which APIs returned data for this query
        st.caption("Data sources for this search")
        providers = (("favor", "FAVOR"), ("myvariant", "MyVariant.info"), ("ensembl", "Ensembl"))
        for column, (key, name) in zip(st.columns(len(providers)), providers):
            if data.get(key):
                column.success(f"{name}: data found")
            else:
                column.info(f"{name}: no data returned")

        st.divider()

    if data.get('success'):
        assembly = data.get("genome_assembly")
        if not assembly and data.get("ensembl") and data["ensembl"].get("mappings"):
            assembly = data["ensembl"]["mappings"][0].get("assembly")
        st.caption(f"**Variant ID:** `{actual_rsid}` | **Genome Assembly:** `{assembly or 'Unavailable'}` | **Source:** {data_mode_label}")
        # Create tabs for organized display
        tab1, tab2, tab3, tab4, tab_ml, tab5 = st.tabs(["Overview", "Visualizations", "Detailed Data", "Export", "ML Analysis", "Help"])

        # Tab 1: Overview
        with tab1:
            if data['favor']:
                fv = data['favor']

                st.markdown("### Basic Information")
                col1, col2, col3, col4 = st.columns(4)

                with col1:
                    st.metric("Gene", fv['gene'] or "N/A")

                with col2:
                    st.metric("Category", fv['category'] or "N/A")

                with col3:
                    st.metric("Exonic Type", fv['exonic_category'] or "N/A")

                with col4:
                    st.metric("Allele Freq", f"{fv['bravo_af']:.4f}" if fv['bravo_af'] is not None else "N/A")

                st.markdown("### Pathogenicity Scores")
                col1, col2, col3, col4 = st.columns(4)

                with col1:
                    st.metric("CADD PHRED", fv['cadd_phred'] if fv['cadd_phred'] is not None else "N/A")

                with col2:
                    st.metric("PolyPhen2 HDIV", fv['polyphen2_hdiv_score'] if fv['polyphen2_hdiv_score'] is not None else "N/A")

                with col3:
                    st.metric("PolyPhen2 HVAR", fv['polyphen2_hvar_score'] if fv['polyphen2_hvar_score'] is not None else "N/A")

                with col4:
                    st.metric("SIFT", fv['sift_score'] if fv['sift_score'] is not None else "N/A")

            # Clinical data from MyVariant
            if data['myvariant']:
                mv = data['myvariant']

                # Only show Clinical Information section if there's actual ClinVar data
                if mv['clinical_significance'] or mv['diseases']:
                    st.divider()
                    st.markdown("### Clinical Information (ClinVar)")

                    if mv['clinical_significance']:
                        st.info(f"**Clinical Significance:** {mv['clinical_significance']}")

                    if mv['diseases']:
                        st.markdown("**Associated Diseases:**")
                        # Show first 3 diseases, rest in expander if more than 3
                        diseases_list = mv['diseases']
                        if len(diseases_list) <= 3:
                            for disease in diseases_list:
                                st.markdown(f"- {disease}")
                        else:
                            # Show first 3
                            for disease in diseases_list[:3]:
                                st.markdown(f"- {disease}")
                            # Rest in expander
                            with st.expander(f"Show {len(diseases_list) - 3} more diseases"):
                                for disease in diseases_list[3:]:
                                    st.markdown(f"- {disease}")

            # Add Ensembl data section
            if data['ensembl']:
                ens = data['ensembl']
                st.divider()
                st.markdown("### Genomic Context")

                col1, col2, col3 = st.columns(3)

                with col1:
                    st.metric("Variant Class", ens['var_class'] or "N/A")

                with col2:
                    st.metric("Consequence", ens['most_severe_consequence'] or "N/A")

                with col3:
                    if ens['mappings']:
                        location = ens['mappings'][0]['location']
                        st.metric("Location", location)

                # Evidence sources
                if ens['evidence']:
                    st.markdown("**Evidence Sources:**")
                    evidence_list = ens['evidence']
                    # If more than 5 sources, use expander
                    if len(evidence_list) <= 3:
                        st.caption(", ".join(evidence_list))
                    else:
                        st.caption(", ".join(evidence_list[:3]) + f", ... (+{len(evidence_list) - 3} more)")
                        with st.expander("Show all evidence sources"):
                            st.caption(", ".join(evidence_list))

                # Clinical significance from Ensembl
                if ens['clinical_significance']:
                    with st.expander("Clinical Significance"):
                        for sig in ens['clinical_significance']:
                            st.write(f"- {sig}")


        # Tab 2: Visualizations
        with tab2:
            if data['favor']:
                fv = data['favor']

                # Pathogenicity scores chart
                st.markdown("### Pathogenicity Scores")
                path_chart = create_pathogenicity_chart(fv)
                if path_chart:
                    st.plotly_chart(path_chart, width="stretch")
                else:
                    st.info("No pathogenicity scores available")

                # Two columns for other charts
                col1, col2 = st.columns(2)

                with col1:
                    st.markdown("### Allele Frequency")
                    af_chart = create_allele_frequency_chart(fv)
                    if af_chart:
                        st.plotly_chart(af_chart, width="stretch")
                    else:
                        st.info("No frequency data available")

                with col2:
                    st.markdown("### Algorithm Consensus")
                    impact_chart = create_variant_impact_chart(fv)
                    if impact_chart:
                        st.plotly_chart(impact_chart, width="stretch")

            else:
                st.warning("No data available for visualizations")

        # Tab 3: Detailed Data

        with tab3:

            if data['favor']:
                fv = data['favor']

                with st.expander("FAVOR Annotation Details", expanded=False):
                    st.markdown(f"**Variant VCF:** `{fv['variant_vcf']}`")
                    st.markdown(f"**Chromosome:** {fv['chromosome']}")
                    st.markdown(f"**Position:** {fv['position']}")
                    st.markdown(f"**Filter Status:** {fv['filter_status']}")

                    if fv['exonic_info']:
                        st.markdown(f"**Exonic Info:** {fv['exonic_info']}")

                    st.markdown(f"**BRAVO AN:** {fv['bravo_an']}" if fv['bravo_an'] else "**BRAVO AN:** N/A")
                    st.markdown(f"**BRAVO AC:** {fv['bravo_ac']}" if fv['bravo_ac'] else "**BRAVO AC:** N/A")
                    st.markdown(f"**Mutation Taster Score:** {fv['mutation_taster_score']}" if fv['mutation_taster_score'] else "**Mutation Taster Score:** N/A")
                    st.markdown(f"**Mutation Assessor Score:** {fv['mutation_assessor_score']}" if fv['mutation_assessor_score'] else "**Mutation Assessor Score:** N/A")
                    st.markdown(f"**MetaSVM Prediction:** {fv['metasvm_pred']}" if fv['metasvm_pred'] else "**MetaSVM Prediction:** N/A")

            if data['myvariant']:
                mv = data['myvariant']

                with st.expander("MyVariant.info Data", expanded=False):
                    st.markdown(f"**Gene:** {mv['gene']}")
                    st.markdown(f"**Consequence:** {mv['consequence']}")
                    st.markdown(f"**CADD Score:** {mv['cadd_score']}")
                    st.markdown(f"**Clinical Significance:** {mv['clinical_significance']}")
                    if mv['diseases']:
                        st.markdown("**Diseases:**")
                        for disease in mv['diseases']:
                            st.markdown(f"- {disease}")

            # Add Ensembl detailed data
            if data['ensembl']:
                ens = data['ensembl']

                with st.expander("Ensembl Data", expanded=False):
                    st.markdown(f"**Name:** {ens['name']}")
                    st.markdown(f"**Variant Class:** {ens['var_class']}")
                    st.markdown(f"**Most Severe Consequence:** {ens['most_severe_consequence']}")

                    if ens['mappings']:
                        st.markdown("**Genomic Mappings:**")
                        for mapping in ens['mappings']:
                            st.markdown(f"- **Location:** {mapping['location']}")
                            st.markdown(f"  - **Alleles:** {mapping['allele_string']}")
                            st.markdown(f"  - **Assembly:** {mapping['assembly']}")

                    if ens['evidence']:
                        st.markdown(f"**Evidence:** {', '.join(ens['evidence'])}")

                    if ens['clinical_significance']:
                        st.markdown("**Clinical Significance:**")
                        for sig in ens['clinical_significance']:
                            st.markdown(f"- {sig}")

                    if ens['synonyms']:
                        st.markdown(f"**Cross-references:** {len(ens['synonyms'])} IDs")

        # Tab 4: Export
        with tab4:
            st.markdown("### Data Summary Table")

            merged_data = {
            "Variant ID": actual_rsid,
            "Gene": data['favor']['gene'] if data['favor'] else (data['myvariant']['gene'] if data['myvariant'] else "N/A"),
            "Category": data['favor']['category'] if data['favor'] else "N/A",
            "Exonic Type": data['favor']['exonic_category'] if data['favor'] else "N/A",
            "Allele Frequency": data['favor']['bravo_af'] if data['favor'] else "N/A",
            "CADD PHRED": data['favor']['cadd_phred'] if data['favor'] else "N/A",
            "Clinical Significance": data['myvariant']['clinical_significance'] if data['myvariant'] else "N/A",
            "Location (Ensembl)": data['ensembl']['mappings'][0]['location'] if data['ensembl'] and data['ensembl']['mappings'] else "N/A",
            "Consequence": data['ensembl']['most_severe_consequence'] if data['ensembl'] else "N/A"
            }

            df = pd.DataFrame([merged_data])
            st.dataframe(df, width="stretch")

            st.markdown("### Export Options")

            col1, col2 = st.columns(2)

            with col1:

                export_data = {
                "variant_id": actual_rsid,
                "favor": data['favor'],
                "myvariant": data['myvariant'],
                "ensembl": data['ensembl']  # Add Ensembl to export
                }

                json_str = json.dumps(export_data, indent=2)
                st.download_button(
                    label="Download JSON",
                    data=json_str,
                    file_name=f"{actual_rsid}_data.json",
                    mime="application/json",
                    width="stretch"
                )

            with col2:
                csv_data = {
                    key: "'" + value if isinstance(value, str) and (
                        value.startswith(("\t", "\r", "\n")) or value.lstrip().startswith(("=", "+", "-", "@"))
                    ) else value
                    for key, value in merged_data.items()
                }
                csv_str = pd.DataFrame([csv_data]).to_csv(index=False)
                st.download_button(
                    label="Download CSV",
                    data=csv_str,
                    file_name=f"{actual_rsid}_data.csv",
                    mime="text/csv",
                    width="stretch"
                )

        # Tab 5: Help
        # Tab ML: Machine Learning & Explainable AI
        with tab_ml:
            st.markdown("### 🤖 ML Variant Pathogenicity Analysis (Educational Prototype)")
            st.info(
                "**Disclaimer:** This ML model estimates *variant pathogenicity classification* "
                "(Pathogenic vs. Benign) from in-silico scores. It is **NOT** a clinical diagnosis "
                "and **NOT** the probability that a patient will develop a disease."
            )

            features = extract_features_from_combined(data)
            ml_res = ml_classifier.predict_variant(features)
            st.session_state["last_variant_data"] = data
            st.session_state["last_ml_result"] = ml_res
            if search_button:
                st.session_state.pop("last_ml_explanation", None)

            gene_disp = (
                (data.get("favor") or {}).get("gene")
                or (data.get("myvariant") or {}).get("gene")
                or data.get("gene_symbol")
                or "Unknown"
            )
            clinvar_sig = (data.get("myvariant") or {}).get("clinical_significance") or "Not reported"

            st.write(f"**Variant:** `{actual_rsid}` | **Gene:** `{gene_disp}` | **Model:** `{ml_res['selected_model']}` (v{ml_res['model_version']})")

            if ml_res["status"] == "insufficient_data":
                st.warning(
                    "⚠️ **Insufficient Data:** The required scores or population frequency "
                    "are unavailable for this variant."
                )
            else:
                col_m1, col_m2, col_m3 = st.columns(3)
                with col_m1:
                    st.metric("ML Predicted Class", ml_res["predicted_label"])
                with col_m2:
                    st.metric("Pathogenic-class probability", f"{ml_res['pathogenic_probability']:.2%}")
                with col_m3:
                    st.metric("ClinVar Significance", str(clinvar_sig))

                cv_lower = str(clinvar_sig).lower()
                if "pathogenic" in cv_lower or "benign" in cv_lower:
                    cv_is_path = "pathogenic" in cv_lower and "benign" not in cv_lower
                    agree = (ml_res["predicted_class"] == 1) == cv_is_path
                    if agree:
                        st.success("✓ ML prediction agrees with ClinVar annotation.")
                    else:
                        st.warning("⚠️ ML prediction disagrees with ClinVar annotation.")

                if search_button:
                    db.log_ml_prediction(
                        variant_id=actual_rsid,
                        model_version=ml_res["model_version"],
                        predicted_classification=ml_res["predicted_label"],
                        estimated_probability=ml_res["pathogenic_probability"],
                        limitations=ml_res["limitations"],
                    )

                st.markdown("#### Input Features & Missingness")
                st.json(features)
                if ml_res["missing_features"]:
                    st.caption(f"Missing features imputed by pipeline: {', '.join(ml_res['missing_features'])}")

                st.markdown("#### Explainable AI (Statistical Contributions ≠ Biological Causation)")
                uses_shap = hasattr(ml_classifier.pipeline, "shap_background_")
                if uses_shap:
                    st.caption("SHAP shows shifts in calibrated probability relative to a training-data background.")
                existing_explanation = st.session_state.get("last_ml_explanation") or {}
                if existing_explanation.get("result") == result:
                    local_exp = existing_explanation["contributions"]
                else:
                    local_exp = explain_individual_prediction(ml_classifier.pipeline, features)
                    st.session_state["last_ml_explanation"] = {
                        "result": result, "variant": data, "model_version": ml_res["model_version"],
                        "contributions": local_exp, "uses_shap": uses_shap,
                    }
                if local_exp:
                    st.plotly_chart(
                        plot_feature_importance(
                            local_exp, "Local SHAP values" if uses_shap else "Individual feature contributions",
                            "contribution", probability=uses_shap,
                        ),
                        width="stretch",
                    )
                global_imp = get_global_feature_importance(ml_classifier.pipeline)
                if global_imp:
                    st.plotly_chart(
                        plot_feature_importance(
                            global_imp, "Mean absolute SHAP" if uses_shap else "Global feature importance",
                            probability=uses_shap,
                        ),
                        width="stretch",
                    )

            with st.expander("Model Evaluation Metrics & Training Info"):
                st.json(ml_classifier.metrics.get("test_metrics", {}))
                st.caption(f"Training samples: {ml_classifier.metrics.get('train_samples')} | Test samples: {ml_classifier.metrics.get('test_samples')}")
                st.caption(ml_res["limitations"])

        with tab5:
            st.markdown("### User Guide")
            st.caption("Comprehensive documentation for variant analysis")

            st.divider()

            st.markdown("### Searching for Variants")
            st.markdown("""
            **Two ways to search:**

            **1. By rsID** (Reference SNP ID)
            - Enter an rsID like rs429358, rs7412
            - Click Search to fetch data directly

            **2. By Gene Symbol**
            - Enter a gene name like APOE, BRCA1, TP53
            - The app automatically finds the most clinically relevant variant for that gene
            - Prioritizes pathogenic/likely pathogenic variants when available

            **Supported gene symbols**:
            - Predefined: APOE, BRCA1, BRCA2, TP53, CFTR, HBB, MTHFR, F5, HFE, LDLR
            - Other genes via API fallback (when available)

            The application fetches data from 3 public APIs simultaneously.
            Results are cached for 1 hour to improve performance.
            """)

            st.divider()

            st.markdown("### Understanding Results")

            with st.expander("Overview Tab", expanded=False):
                st.markdown("""
                **Basic Information**: Gene name, variant category, allele frequency

                **Pathogenicity Scores**: CADD, PolyPhen2, SIFT predictions

                **Clinical Information**: ClinVar significance and disease associations

                **Genomic Context**: Ensembl variant class, consequence, and chromosomal location
                """)

            with st.expander("Visualizations Tab", expanded=False):
                st.markdown("""
                **Pathogenicity Prediction Chart**

                Color interpretation:
                - Green: Benign or Tolerated
                - Yellow: Uncertain significance
                - Red: Deleterious or Pathogenic

                **Population Allele Frequency**

                ACMG-inspired evidence summary (not a clinical ACMG/AMP classification):
                - Common (≥5%): Normal polymorphism
                - Low Frequency (0.5-5%): May be clinically relevant
                - Rare (0.05-0.5%): Potentially pathogenic
                - Very Rare (<0.05%): Strong disease association candidate

                **Algorithm Consensus**

                Multi-algorithm agreement summary:
                - Likely Pathogenic: 2+ algorithms predict damaging
                - Uncertain Significance: Mixed predictions
                - Likely Benign: Most algorithms predict tolerated
                """)

            with st.expander("Detailed Data Tab", expanded=False):
                st.markdown("""
                Complete raw data from each API source:

                **FAVOR API**: 184+ functional annotation fields including conservation scores

                **MyVariant.info**: ClinVar clinical significance and dbSNP cross-references

                **Ensembl REST API**: Genomic coordinates, population frequencies, and evidence sources
                """)

            with st.expander("Export Tab", expanded=False):
                st.markdown("""
                Download variant data in two formats:

                **JSON**: Complete structured data from all three APIs

                **CSV**: Summary table suitable for spreadsheet analysis
                """)

            st.divider()

            st.markdown("### Variant Identifiers")
            st.markdown("""
            **rsID (Reference SNP cluster ID)**

            A unique identifier assigned by dbSNP to genetic variants.

            Examples:
            - rs429358: APOE ε4 allele (Alzheimer disease risk factor)
            - rs7412: APOE ε2 allele (protective allele)
            - rs1815739: ACTN3 R577X (athletic performance variant)

            **Gene Symbol**

            Standard gene names from HGNC (HUGO Gene Nomenclature Committee).

            Examples:
            - APOE: Apolipoprotein E (maps to rs429358)
            - BRCA1: Breast cancer type 1 susceptibility protein (maps to rs80357906)
            - TP53: Tumor protein p53 (maps to rs28934576)
            - CFTR: Cystic fibrosis transmembrane conductance regulator (maps to rs113993960)

            When you search by gene symbol, the app automatically selects the most clinically
            relevant variant based on ClinVar pathogenicity classifications.
            """)

            st.divider()

            st.markdown("### Data Sources")
            st.markdown("""
            This application integrates three complementary public genomics APIs:

            **FAVOR API** ([docs.genohub.org](https://docs.genohub.org/))
            - Comprehensive functional annotation database
            - Pathogenicity scores and conservation metrics

            **MyVariant.info** ([myvariant.info](https://myvariant.info/))
            - ClinVar clinical significance data
            - Disease-variant associations

            **Ensembl REST API** ([rest.ensembl.org](https://rest.ensembl.org/))
            - Authoritative genomic coordinates
            - Population frequency data

            All interpretations follow ACMG variant classification guidelines.
            """)

            st.divider()

            st.markdown("### Usage Notes")
            st.markdown("""
            **API Status Indicators**: Check marks (✓/✗) show which APIs successfully returned data for your query.

            **Caching**: Live variant results can be cached for up to one hour.

            **ClinVar Data**: Not all variants have clinical significance annotations. This is expected for common benign polymorphisms.

            **Mock Data Mode**: Toggle "Use Real API" off in the sidebar to explore the interface with sample data.
            """)

    elif use_real_api:
        st.error(f"No public provider returned usable annotations for {variant_id}.")
        st.caption("Check the identifier or retry in a moment. Turn off Use Real API to try the bundled examples.")

    if not use_real_api:
        # Preserve the bundled raw examples alongside any reference record.
        st.info("Using Mock Data (Real API disabled)")

        try:
            favor_mock = client.load_mock_data("favor_mock.json")
            favor_mock2 = client.load_mock_data("favor_mock2.json")
            gtex_mock = client.load_mock_data("gtex_mock.json")

            tab1, tab2, tab3 = st.tabs(["FAVOR Basic", "FAVOR Regulatory", "GTEx"])

            with tab1:
                if favor_mock:
                    st.success("Mock FAVOR data loaded")
                    st.json(favor_mock)

            with tab2:
                if favor_mock2:
                    st.success("Mock FAVOR regulatory data loaded")
                    st.json(favor_mock2)

            with tab3:
                if gtex_mock:
                    st.success("Mock GTEx data loaded")
                    st.json(gtex_mock)

        except (OSError, ValueError):
            st.error("The bundled examples could not be opened. Check that the mock_data folder is present.")

# Footer
st.divider()
st.caption("Genetic Data Explorer | Data from FAVOR API & MyVariant.info & Ensembl")
