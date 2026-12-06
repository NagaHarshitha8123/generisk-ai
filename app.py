import streamlit as st
import sys
import os
import re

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
    render_dashboard,
    render_family_history,
    render_inheritance_calculator,
    render_patient_profile,
    render_risk_interpretation,
)
import pandas as pd
import json
import plotly.graph_objects as go
import plotly.express as px

# Page configuration
st.set_page_config(
    page_title="GeneRisk AI — Genetic Data Explorer",
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="expanded"
)

# Custom CSS for One Dark Atom theme
st.markdown("""
<style>
    /* Global font - Consolas */
    html, body, [class*="css"], .stMarkdown, .stText, p, h1, h2, h3, h4, h5, h6,
    .stButton button, .stTextInput input, .stSelectbox, div, span {
        font-family: 'Consolas', 'Monaco', 'Courier New', monospace !important;
    }

    /* Background color - Light grayish white */
    .stApp {
        background-color: #f5f5f5 !important;
    }

    /* Main content area */
    .main .block-container {
        background-color: #fafafa !important;
    }

    /* Sidebar background */
    [data-testid="stSidebar"] {
        background-color: #e8e8e8 !important;
    }
            
    [data-testid="stIconMaterial"] {
        text-indent: -9999px !important;
        display: inline-block !important;
        width: 0 !important;
        overflow: hidden !important;
    }
            


    [data-testid="StyledLinkIconContainer"],
    [data-testid="collapsedControl"],
    .stExpander [data-testid="StyledLinkIconContainer"],
    .stExpander svg,
    button[kind="header"] svg,
    span[data-baseweb="icon"],
    [data-testid="stSidebarNav"] button svg,
    [data-testid="baseButton-header"] svg,
    [data-testid="baseButton-headerNoPadding"] svg,
    button[aria-label*="Collapse"] svg,
    button[aria-label*="collapse"] svg,
    .css-1kyxreq svg,
    [class*="viewerBadge"],
    details summary svg,
    summary svg {
        display: none !important;
        visibility: hidden !important;
    }

    /* One Dark Atom theme colors for headings */
    .stMarkdown h1 {
        color: #61afef !important;  /* Blue */
    }

    /* Main title - Blue without glow */
    h1 {
        color: #61afef !important;
    }

    .stMarkdown h2 {
        color: #e06c75 !important;  /* Red */
    }

    .stMarkdown h3 {
        color: #98c379 !important;  /* Green */
    }

    .stMarkdown h4 {
        color: #e5c07b !important;  /* Yellow */
    }

    /* Tab text color */
    .stTabs [data-baseweb="tab-list"] button {
        color: #4a4a4a !important;
    }

    .stTabs [data-baseweb="tab-list"] button[aria-selected="true"] {
        color: #61afef !important;
    }

    /* Help tab (5th tab) - Red color */
    .stTabs [data-baseweb="tab-list"] button:nth-child(5) {
        color: #e06c75 !important;
    }

    .stTabs [data-baseweb="tab-list"] button:nth-child(5)[aria-selected="true"] {
        color: #e06c75 !important;
        font-weight: bold !important;
    }

    /* Sidebar small caption text */
    .sidebar-caption {
        font-size: 0.75rem !important;
        color: #5c6370 !important;
        line-height: 1.2 !important;
    }

    /* Smaller metric labels and values */
    [data-testid="stMetricLabel"] {
        font-size: 0.85rem !important;
    }

    [data-testid="stMetricValue"] {
        font-size: 1.1rem !important;
        white-space: nowrap !important;
        overflow: hidden !important;
        text-overflow: ellipsis !important;
        max-width: 100% !important;
        display: block !important;
    }

    /* Metric hover to show full content */
    [data-testid="stMetric"]:hover [data-testid="stMetricValue"] {
        overflow: visible !important;
        white-space: normal !important;
        background-color: #ffffff !important;
        border: 1px solid #e06c75 !important;
        padding: 4px 8px !important;
        border-radius: 4px !important;
        box-shadow: 0 2px 8px rgba(0,0,0,0.15) !important;
        z-index: 1000 !important;
        position: relative !important;
    }

    /* Smaller API status boxes */
    .api-status-box {
        padding: 8px 12px !important;
        font-size: 0.85rem !important;
        border-radius: 6px !important;
    }

    /* Make success/error alerts more compact */
    .stAlert {
        padding: 0.5rem 0.75rem !important;
    }

    [data-testid="stNotification"] > div {
        padding: 0.5rem 0.75rem !important;
        font-size: 0.85rem !important;
    }


    /* Gene icon positioning - next to main title */
    .gene-icon {
        position: absolute;
        top: -20px;
        right: 0px;
        width: 180px;
        height: 180px;
        opacity: 0.7;
        z-index: 999;
    }

    /* Make title container relative for icon positioning */
    .main h1 {
        position: relative;
    }
</style>
""", unsafe_allow_html=True)

# Add gene icon at top right
st.markdown("""
<img src="https://cdn-icons-png.flaticon.com/512/10004/10004916.png" class="gene-icon" alt="Gene Icon">
""", unsafe_allow_html=True)

# Initialize API client
@st.cache_resource
def get_api_client():
    return GeneticDataAPIClient()

client = get_api_client()

# Sidebar - Navigation
nav_page = st.sidebar.radio(
    "Navigation",
    [
        "Genetic Explorer & ML Analysis",
        "Dashboard",
        "Patient Profile",
        "Family History",
        "Inheritance Calculator",
        "Genetic Risk Interpretation",
        "Analysis History",
    ],
)

if nav_page == "Dashboard":
    render_dashboard(db)
    st.stop()
elif nav_page == "Patient Profile":
    render_patient_profile(db)
    st.stop()
elif nav_page == "Family History":
    render_family_history(db)
    st.stop()
elif nav_page == "Inheritance Calculator":
    render_inheritance_calculator()
    st.stop()
elif nav_page == "Genetic Risk Interpretation":
    render_risk_interpretation(db)
    st.stop()
elif nav_page == "Analysis History":
    render_analysis_history(db)
    st.stop()

# Header
st.title("Genetic Data Explorer")
st.markdown("**Comprehensive variant annotation from multiple data sources**")
st.divider()

# Sidebar - Settings
st.sidebar.title("Settings")

# Toggle for Mock vs Real API
use_real_api = st.sidebar.checkbox(
    "Use Real API",
    value=True,
    help="Toggle between real API calls and mock data"
)

if use_real_api:
    st.sidebar.success("Using Real APIs")
else:
    st.sidebar.info("Using Mock Data")

# Sidebar - Data Sources
st.sidebar.divider()
st.sidebar.subheader("Data Sources")
st.sidebar.markdown("""
**[FAVOR API](https://docs.genohub.org/)**
<span class="sidebar-caption">Functional annotation, pathogenicity scores</span>

**[MyVariant.info](https://myvariant.info/)**
<span class="sidebar-caption">Clinical significance, disease associations</span>

**[Ensembl REST API](https://rest.ensembl.org/)**
<span class="sidebar-caption">Genomic coordinates, population frequencies</span>
""", unsafe_allow_html=True)

# Sidebar - Stats
st.sidebar.divider()
st.sidebar.subheader("Quick Stats")
st.sidebar.metric("APIs Integrated", "3")  # Changed from 2 to 3
st.sidebar.metric("Data Fields", "200+")   # Updated

# Main search section
st.subheader("Variant Annotation Search")

# Search input
col1, col2 = st.columns([4, 1])

with col1:
    variant_id = st.text_input(
        "Variant rsID or Gene Symbol",
        value="",
        placeholder="Type in Variant rsID or Gene Symbol",
        label_visibility="collapsed"
    )

with col2:
    search_button = st.button("Search", type="primary", use_container_width=True)

# Quick select examples
st.caption("Quick examples:")
col1, col2, col3, col4, col5, col6 = st.columns(6)

with col1:
    if st.button("rs429358", use_container_width=True):
        variant_id = "rs429358"
        search_button = True

with col2:
    if st.button("rs7412", use_container_width=True):
        variant_id = "rs7412"
        search_button = True

with col3:
    if st.button("APOE", use_container_width=True):
        variant_id = "APOE"
        search_button = True

with col4:
    if st.button("BRCA1", use_container_width=True):
        variant_id = "BRCA1"
        search_button = True

with col5:
    if st.button("TP53", use_container_width=True):
        variant_id = "TP53"
        search_button = True

with col6:
    if st.button("Clear", use_container_width=True):
        variant_id = ""

st.divider()

# API Status Display (always visible)
st.caption("API Connection Status:")
status_col1, status_col2, status_col3 = st.columns(3)

with status_col1:
    st.markdown('<div class="api-status-box">', unsafe_allow_html=True)
    st.success("✓ FAVOR API", icon="😊")
    st.markdown('</div>', unsafe_allow_html=True)

with status_col2:
    st.markdown('<div class="api-status-box">', unsafe_allow_html=True)
    st.success("✓ MyVariant.info", icon="😊")
    st.markdown('</div>', unsafe_allow_html=True)

with status_col3:
    st.markdown('<div class="api-status-box">', unsafe_allow_html=True)
    st.success("✓ Ensembl REST", icon="😊")
    st.markdown('</div>', unsafe_allow_html=True)

st.divider()

# Visualization functions are imported from src.visualizations


@st.cache_resource
def get_database():
    db = GeneRiskDatabase()
    seed_synthetic_patients(db)
    return db


@st.cache_resource
def get_ml_classifier():
    return VariantMLClassifier()


db = get_database()
ml_classifier = get_ml_classifier()

# Cached API fetch function to avoid redundant requests
@st.cache_data(ttl=3600)  # Cache for 1 hour
def fetch_variant_data_cached(variant_id: str):
    """Fetch variant data with caching to improve performance"""
    return client.get_combined_data(variant_id)

# Search functionality
if search_button and variant_id:
    # Determine if input is rsID or gene symbol
    is_rsid = bool(re.match(r'^rs\d+$', variant_id.strip(), re.IGNORECASE))

    search_query = variant_id.strip()
    actual_rsid = None
    display_title = None

    if not is_rsid:
        # Input is likely a gene symbol, convert to rsID
        gene_name = search_query.upper()
        st.info(f"Searching for gene symbol: {gene_name}")
        with st.spinner(f"Finding representative variant for gene {gene_name}..."):
            actual_rsid = client.query_gene_to_rsid(search_query)

        if actual_rsid:
            st.success(f"Found variant {actual_rsid} for gene {gene_name}")
            display_title = f"{gene_name} ({actual_rsid})"
        else:
            st.error(f"No variants found for gene: {gene_name}")
            st.stop()
    else:
        actual_rsid = search_query
        display_title = actual_rsid

    st.subheader(f"Results for: {display_title}")

    if use_real_api:
        # Use Real API with caching
        with st.spinner(f"Fetching data for {actual_rsid}..."):
            data = fetch_variant_data_cached(actual_rsid)
        data_mode_label = "Live Public APIs (FAVOR / MyVariant.info / Ensembl)"
    else:
        offline_record = get_offline_variant(actual_rsid) or get_offline_variant(search_query)
        if offline_record:
            data = offline_record
            data_mode_label = "Offline Demonstration Mode (Reference / Synthetic Data)"
            st.warning("⚠️ **OFFLINE DEMONSTRATION MODE**: Displaying local reference variant data. Missing in-silico scores are marked as N/A and are not fabricated.")
        else:
            data = {"success": False}
            data_mode_label = "Offline Demonstration Mode"

    if use_real_api:
        # Show which APIs returned data for this query
        st.caption("Data Retrieved from:")
        status_result_col1, status_result_col2, status_result_col3 = st.columns(3)
        with status_result_col1:
            if data.get('favor'):
                st.success("✓ FAVOR", icon="😊")
            else:
                st.error("✗ FAVOR", icon="😔")
        with status_result_col2:
            if data.get('myvariant'):
                st.success("✓ MyVariant", icon="😊")
            else:
                st.error("✗ MyVariant", icon="😔")
        with status_result_col3:
            if data.get('ensembl'):
                st.success("✓ Ensembl", icon="😊")
            else:
                st.error("✗ Ensembl", icon="😔")

        st.divider()

        if data.get('success'):
            assembly = data.get("genome_assembly")
            if not assembly and data.get("ensembl") and data["ensembl"].get("mappings"):
                assembly = data["ensembl"]["mappings"][0].get("assembly", "GRCh38")
            st.caption(f"**Variant ID:** `{actual_rsid}` | **Genome Assembly:** `{assembly or 'GRCh38 (Default)'}` | **Source:** {data_mode_label}")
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
                        st.metric("Allele Freq", f"{fv['bravo_af']:.4f}" if fv['bravo_af'] else "N/A")
                    
                    st.markdown("### Pathogenicity Scores")
                    col1, col2, col3, col4 = st.columns(4)
                    
                    with col1:
                        st.metric("CADD PHRED", fv['cadd_phred'] or "N/A")
                    
                    with col2:
                        st.metric("PolyPhen2 HDIV", fv['polyphen2_hdiv_score'] or "N/A")
                    
                    with col3:
                        st.metric("PolyPhen2 HVAR", fv['polyphen2_hvar_score'] or "N/A")
                    
                    with col4:
                        st.metric("SIFT", fv['sift_score'] or "N/A")
                    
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
                
                else:
                    st.warning("No data available for this variant")
            
            # Tab 2: Visualizations
            with tab2:
                if data['favor']:
                    fv = data['favor']
                    
                    # Pathogenicity scores chart
                    st.markdown("### Pathogenicity Scores")
                    path_chart = create_pathogenicity_chart(fv)
                    if path_chart:
                        st.plotly_chart(path_chart, use_container_width=True)
                    else:
                        st.info("No pathogenicity scores available")
                    
                    # Two columns for other charts
                    col1, col2 = st.columns(2)
                    
                    with col1:
                        st.markdown("### Allele Frequency")
                        af_chart = create_allele_frequency_chart(fv)
                        if af_chart:
                            st.plotly_chart(af_chart, use_container_width=True)
                        else:
                            st.info("No frequency data available")
                    
                    with col2:
                        st.markdown("### Algorithm Consensus")
                        impact_chart = create_variant_impact_chart(fv)
                        if impact_chart:
                            st.plotly_chart(impact_chart, use_container_width=True)
                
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
                "Variant ID": variant_id,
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
                st.dataframe(df, use_container_width=True)
                
                st.markdown("### Export Options")
                
                col1, col2 = st.columns(2)
                
                with col1:
 
                    export_data = {
                    "variant_id": variant_id,
                    "favor": data['favor'],
                    "myvariant": data['myvariant'],
                    "ensembl": data['ensembl']  # Add Ensembl to export
                    }

                    json_str = json.dumps(export_data, indent=2)
                    st.download_button(
                        label="Download JSON",
                        data=json_str,
                        file_name=f"{variant_id}_data.json",
                        mime="application/json",
                        use_container_width=True
                    )
                
                with col2:
                    csv_str = df.to_csv(index=False)
                    st.download_button(
                        label="Download CSV",
                        data=csv_str,
                        file_name=f"{variant_id}_data.csv",
                        mime="text/csv",
                        use_container_width=True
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
                        "⚠️ **Insufficient Data:** Core computational features (CADD, PolyPhen2, SIFT) "
                        "are unavailable for this variant. No ML prediction was forced."
                    )
                else:
                    col_m1, col_m2, col_m3 = st.columns(3)
                    with col_m1:
                        st.metric("ML Predicted Class", ml_res["predicted_label"])
                    with col_m2:
                        st.metric("Model Pathogenic Prob.", f"{ml_res['pathogenic_probability']:.2%}")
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
                    local_exp = explain_individual_prediction(ml_classifier.pipeline, features)
                    if local_exp:
                        st.plotly_chart(
                            plot_feature_importance(local_exp, "Individual Variant Feature Contributions", "contribution"),
                            use_container_width=True,
                        )
                    global_imp = get_global_feature_importance(ml_classifier.pipeline)
                    if global_imp:
                        st.plotly_chart(
                            plot_feature_importance(global_imp, "Global Model Feature Importance (Top 10)", "importance"),
                            use_container_width=True,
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

                    Rarity classification (ACMG guidelines):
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

                **Caching**: Search results are cached for one hour. Refresh the page to clear cached data.

                **ClinVar Data**: Not all variants have clinical significance annotations. This is expected for common benign polymorphisms.

                **Mock Data Mode**: Toggle "Use Real API" off in the sidebar to explore the interface with sample data.
                """)

        else:
            st.error(f"Failed to retrieve data for {variant_id}")
            st.info("Try using mock data mode or verify the variant ID is valid")
    
    else:
        # Use Mock Data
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
        
        except Exception as e:
            st.error(f"Error loading mock data: {e}")

# Footer
st.divider()
st.caption("Genetic Data Explorer | Data from FAVOR API & MyVariant.info & Ensembl")