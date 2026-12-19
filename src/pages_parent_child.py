"""Parent-to-Child Risk page for GeneRisk AI (educational prototype)."""

import os
import pandas as pd
import streamlit as st

from src.mendelian import calculate_mendelian_inheritance
from src.ml_classifier import extract_features_from_combined
from src.offline_data import get_offline_variant
from src.parental_analysis import MODE_MAP, analyze_parental_variants, _gt_to_autosomal, _gt_to_x_father, _gt_to_x_mother
from src.pedigree import normalize_pedigree, pedigree_template
from src.variant_workspace import MAX_BYTES, parse_synthetic_vcf
from src.visualizations import create_mendelian_probability_chart

DEMO_PARENT_A_VCF = (
    "##fileformat=VCFv4.3\n##reference=hg38\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tPARENT_A\n"
    "11\t5227002\trs334\tT\tA\t.\tPASS\t.\tGT\t0/1\n"
)
DEMO_PARENT_B_VCF = (
    "##fileformat=VCFv4.3\n##reference=hg38\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tPARENT_B\n"
    "11\t5227002\trs334\tT\tA\t.\tPASS\t.\tGT\t0/1\n"
)
_EXAMPLES_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data", "examples")
BUNDLED_COUPLE_EXAMPLES = {
    "HBB rs334 (Carrier x Carrier, AR)": ("hbb_carrier_a.vcf", "hbb_carrier_b.vcf"),
    "BRCA1 rs80357906 (One Affected Parent, AD)": ("brca1_ad_a.vcf", "brca1_ad_b.vcf"),
    "F8 (Carrier Mother, XLR)": ("f8_xlr_a.vcf", "f8_xlr_b.vcf"),
    "CFTR (Compound Heterozygosity, AR)": ("cftr_comphet_a.vcf", "cftr_comphet_b.vcf"),
}
_KNOWN_LOCI_TO_GENE = {
    ("11", 5227002, "T", "A"): ("HBB", "rs334"),
    ("7", 117559590, "CTT", "C"): ("CFTR", "rs113993960"),
    ("7", 117587806, "G", "A"): ("CFTR", ""),
    ("17", 43071077, "G", "A"): ("BRCA1", "rs80357906"),
    ("13", 32340300, "T", "C"): ("BRCA2", "rs80359550"),
    ("19", 44908684, "T", "C"): ("APOE", "rs429358"),
    ("X", 154837700, "G", "A"): ("F8", ""),
}


def _alleles_to_records(alleles):
    records = []
    for a in alleles:
        gene, rsid = _KNOWN_LOCI_TO_GENE.get((a.chromosome, a.position, a.ref, a.alt), ("", a.rsid_hint))
        records.append({
            "chrom": a.chromosome,
            "pos": a.position,
            "ref": a.ref,
            "alt": a.alt,
            "gene": gene,
            "rsid": rsid,
            "genotype": a.genotype,
        })
    return records


def _plain_language_summary(entry: dict) -> str:
    probs = entry.get("child_probabilities") or {}
    aff = probs.get("affected_conditional", 0.0) * 100.0
    car = probs.get("carrier_conditional", 0.0) * 100.0
    return (
        f"For {entry['gene']} ({entry['mode']} inheritance) with parental genotypes "
        f"{entry['parent1_genotype']} and {entry['parent2_genotype']}, the conditional probability "
        f"of an affected child is {aff:.1f}% and a carrier is {car:.1f}%. "
        "These theoretical single-gene expectations assume complete penetrance and do not measure personal clinical risk."
    )


def render_parent_child_risk(ml_classifier, session_demo: bool = False) -> None:
    st.title("Parent-to-Child Risk")
    st.caption(
        "Compare two synthetic parental VCFs for Mendelian offspring probabilities alongside separate ML pathogenicity scores."
    )
    st.warning(
        "**Educational Only:** This tool is an academic prototype, not a clinical diagnostic system. "
        "Mendelian inheritance probabilities and ML pathogenicity scores are separate metrics. "
        "Uploaded files are processed in memory only."
    )

    col_demo, col_del = st.columns([3, 1])
    selected_example = col_demo.selectbox("Bundled synthetic couple example", ["None"] + list(BUNDLED_COUPLE_EXAMPLES.keys()))
    if col_del.button("Delete session data"):
        for k in ("pc_demo_loaded", "pc_selected_example", "last_parent_child_result", "pedigree_autofill"):
            st.session_state.pop(k, None)
        st.success("Session data cleared.")
        st.rerun()

    consent = st.checkbox(
        "I consent to process these synthetic VCF files in memory only (not saved to disk).",
        value=st.session_state.get("pc_demo_loaded", False),
    )

    if st.button("Load demo couple"):
        st.session_state["pc_demo_loaded"] = True
        if selected_example == "None":
            st.session_state["pc_selected_example"] = "HBB rs334 (Carrier x Carrier, AR)"
        else:
            st.session_state["pc_selected_example"] = selected_example

    with st.expander("Limitations & Scope"):
        st.markdown(
            "- **Educational use only:** Not a clinical diagnosis or personal disease-risk estimate.\n"
            "- **Not ACMG/AMP classification:** Does not apply clinical variant interpretation criteria.\n"
            "- **Limited gene list:** Covers only the curated genes in `data/gene_inheritance.json`.\n"
            "- **In-memory processing:** Uploaded VCFs are processed in memory only and never written to disk."
        )

    if not consent and not st.session_state.get("pc_demo_loaded"):
        st.info("Please check the in-memory consent box above or click **Load demo couple** to continue.")
        return

    with st.form("parent_child_form"):
        assembly = st.selectbox("VCF reference assembly", ["GRCh38", "GRCh37"])
        c1, c2 = st.columns(2)
        up_a = None if session_demo else c1.file_uploader("Parent A synthetic VCF", type=["vcf"])
        up_b = None if session_demo else c2.file_uploader("Parent B synthetic VCF", type=["vcf"])
        if not session_demo:
            st.caption("Application limit: 256 KiB per file, up to 20 variants. Streamlit's 200MB label is a framework default.")
        confirmed = st.checkbox("Both files contain synthetic records", value=st.session_state.get("pc_demo_loaded", False))
        submitted = st.form_submit_button("Analyze Parent-to-Child Risk", type="primary")

    if not submitted and not st.session_state.get("pc_demo_loaded"):
        return

    try:
        if st.session_state.get("pc_demo_loaded") and (up_a is None or up_b is None):
            ex_name = st.session_state.get("pc_selected_example", "HBB rs334 (Carrier x Carrier, AR)")
            fa, fb = BUNDLED_COUPLE_EXAMPLES[ex_name]
            with open(os.path.join(_EXAMPLES_DIR, fa), "rb") as f1, open(os.path.join(_EXAMPLES_DIR, fb), "rb") as f2:
                alleles_a, _ = parse_synthetic_vcf(f1.read(), "GRCh38")
                alleles_b, _ = parse_synthetic_vcf(f2.read(), "GRCh38")
        else:
            if up_a is None or up_b is None or not confirmed:
                st.error("Upload both synthetic VCFs and confirm that both contain synthetic records.")
                return
            if up_a.size > MAX_BYTES or up_b.size > MAX_BYTES:
                st.error("Each VCF must be 256 KiB or smaller.")
                return
            alleles_a, _ = parse_synthetic_vcf(up_a.getvalue(), assembly)
            alleles_b, _ = parse_synthetic_vcf(up_b.getvalue(), assembly)
    except ValueError as exc:
        st.error(str(exc))
        return

    res = analyze_parental_variants(_alleles_to_records(alleles_a), _alleles_to_records(alleles_b))
    st.session_state["last_parent_child_result"] = res
    if res["variants"]:
        first = res["variants"][0]
        ped = pedigree_template()
        for row in ped:
            if row["ID"] == "P1":
                row["Genotype"] = first["parent1_genotype"].replace("|", "/") if first["parent1_genotype"] != "unknown" else "Unknown"
            elif row["ID"] == "P2":
                row["Genotype"] = first["parent2_genotype"].replace("|", "/") if first["parent2_genotype"] != "unknown" else "Unknown"
        st.session_state["pedigree_autofill"] = normalize_pedigree(ped)
    for alert in res["compound_heterozygosity"]:
        st.warning(alert["note"])

    if not res["variants"]:
        st.info("No matching variants found in the supported inheritance gene list.")
        return

    for entry in res["variants"]:
        st.subheader(f"{entry['gene']} — {entry['chrom']}:{entry['pos']} {entry['ref']}>{entry['alt']} ({entry['mode']})")
        mode_full = MODE_MAP[entry["mode"]]
        if mode_full in ("autosomal_dominant", "autosomal_recessive"):
            m1 = _gt_to_autosomal(entry["parent1_genotype"], mode_full)
            m2 = _gt_to_autosomal(entry["parent2_genotype"], mode_full)
        else:
            m1 = _gt_to_x_mother(entry["parent1_genotype"], mode_full)
            m2 = _gt_to_x_father(entry["parent2_genotype"], mode_full)
        mend = calculate_mendelian_inheritance(mode_full, m1, m2)

        off_var = get_offline_variant(entry["gene"])
        ml_res = ml_classifier.predict_variant(extract_features_from_combined(off_var)) if off_var else {"status": "insufficient_data"}

        m_col, ml_col = st.columns(2)
        probs = entry.get("child_probabilities") or {}
        m_col.metric("Mendelian Affected Prob. (Conditional)", f"{probs.get('affected_conditional', 0.0):.1%}")
        ml_prob = ml_res.get("pathogenic_probability")
        ml_col.metric("ML Pathogenicity Score (Separate)", f"{ml_prob:.1%}" if ml_prob is not None else "Insufficient data")

        if mend.get("status") == "ok":
            st.table(pd.DataFrame(mend["punnett_square"], index=mend["parent1_gametes"], columns=mend["parent2_gametes"]))
            st.plotly_chart(create_mendelian_probability_chart(probs), use_container_width=True)

        st.write(_plain_language_summary(entry))
