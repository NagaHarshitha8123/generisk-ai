"""Streamlit workspace for synthetic VCF and rsID batches."""
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from time import monotonic

import pandas as pd
import plotly.express as px
import streamlit as st

from src.variant_workspace import (
    CHROMOSOMES, LENGTHS, MAX_ALLELES, MAX_BYTES, VariantAllele, parse_rsid_batch, parse_synthetic_vcf,
)
from src.workspace_annotations import AnnotationUnavailable, annotate_workspace_input, workspace_summary

SYNTHETIC_VCF = (
    "##fileformat=VCFv4.2\n##reference=GRCh38\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    "11\t5227002\trs334\tT\tA\t.\tPASS\t.\n"
    "19\t44908684\trs429358\tT\tC\t.\tPASS\t.\n"
)

EVIDENCE_COLUMNS = [
    "Input", "Resolved variant", "Status", "Assembly", "Gene", "Consequence", "Evidence category",
    "Reported assertions", "Reported review status", "Reported conditions", "gnomAD alternate frequency", "Annotation sources",
]
ML_COLUMNS = ["Input", "Resolved variant", "ML predicted class", "ML class probability"]


@lru_cache(maxsize=256)
def _annotate(query, live, hour):
    # The hour participates in the cache key. Exceptions leave no cache entry.
    return annotate_workspace_input(query, live)


def _lookup(query, live, hour):
    try:
        data = _annotate(query, live, hour)
    except AnnotationUnavailable as exc:
        return None, str(exc)
    if data:
        return data, "Annotated"
    if live and isinstance(query, VariantAllele) and not query.is_snv:
        return None, "No exact short-variant match by rsID"
    return None, "No exact matching annotation"


def _analyze(queries, live, classifier):
    rows = []
    progress = st.progress(0.0, text="Annotating batch")
    hour = int(monotonic() // 3600)
    with ThreadPoolExecutor(max_workers=3) as pool:
        futures = [pool.submit(_lookup, query, live, hour) for query in queries]
        for index, (query, future) in enumerate(zip(queries, futures), start=1):
            data, status = future.result()
            row = workspace_summary(query, data, classifier)
            row["Status"] = status
            rows.append(row)
            progress.progress(index / len(queries), text=f"Processed {index} of {len(queries)}")
    progress.empty()
    return rows


def _render_chromosomes(frame):
    available = frame.loc[
        frame["Assembly"].isin(LENGTHS) & frame["Chromosome"].isin(CHROMOSOMES) & frame["Position"].notna()
    ]
    if available.empty:
        st.info("No chromosome positions are available for this batch.")
        return
    assembly = st.selectbox("Map assembly", available["Assembly"].unique())
    available = available.loc[available["Assembly"] == assembly]
    chroms = [chrom for chrom in CHROMOSOMES if chrom in set(available["Chromosome"])]
    chrom = st.selectbox("Chromosome", ["All in batch", *chroms])
    if chrom != "All in batch":
        available = available.loc[available["Chromosome"] == chrom]
    fig = px.scatter(
        available, x="Position", y="Chromosome", color="Evidence category", hover_name="Input",
        category_orders={"Chromosome": chroms}, hover_data=["Resolved variant", "Status"],
    )
    fig.update_traces(marker={"size": 13})
    fig.update_yaxes(type="category", categoryorder="array", categoryarray=chroms)
    fig.update_xaxes(title="Position (bp)", tickformat=",d", rangeslider_visible=chrom != "All in batch")
    if chrom != "All in batch":
        fig.update_xaxes(range=[1, LENGTHS[assembly][CHROMOSOMES.index(chrom)]])
    fig.update_layout(height=440)
    st.plotly_chart(fig, width="stretch")


def render_variant_workspace(classifier, session_demo=False):
    st.title("Batch Variant Workspace")
    st.caption(
        f"Use synthetic VCFs or public rsIDs. Each batch supports up to {MAX_ALLELES} variants. "
        "VCF sample columns are ignored, and batch results stay in this session."
    )
    st.download_button("Download synthetic GRCh38 example", SYNTHETIC_VCF, "synthetic_example.vcf", mime="text/plain")
    mode = st.radio("Input type", ["Bundled synthetic VCF" if session_demo else "Synthetic VCF", "Public rsIDs"], horizontal=True)
    with st.form("workspace_batch"):
        live = False if session_demo else st.checkbox(
            "Query public annotation services", value=False, help="Only allele coordinates or public identifiers are sent.",
        )
        if mode == "Bundled synthetic VCF":
            st.caption("This hosted demo uses the bundled sample. File uploads and live queries are disabled.")
        elif mode == "Synthetic VCF":
            assembly = st.selectbox("VCF reference assembly", ["GRCh38", "GRCh37"])
            upload = st.file_uploader("Uncompressed synthetic VCF", type=["vcf"])
            st.caption("Application limit: 256 KiB per file, up to 20 variants. Streamlit's 200MB label is a framework default.")
            confirmed = st.checkbox("This file contains synthetic records")
        else:
            identifiers = st.text_area("Public rsIDs", placeholder="rs334, rs429358", max_chars=1024)
        submitted = st.form_submit_button("Analyze batch", type="primary")
    if submitted:
        try:
            if mode == "Bundled synthetic VCF":
                queries, issues = parse_synthetic_vcf(SYNTHETIC_VCF.encode(), "GRCh38")
            elif mode == "Synthetic VCF":
                if upload is None or not confirmed:
                    raise ValueError("Choose a synthetic VCF and confirm that its records are synthetic.")
                if upload.size > MAX_BYTES:
                    raise ValueError("The VCF exceeds 256 KiB.")
                queries, issues = parse_synthetic_vcf(upload.getvalue(), assembly)
            else:
                queries, issues = parse_rsid_batch(identifiers), []
        except ValueError as exc:
            st.error(str(exc))
            return
        if not queries:
            st.warning("The file has no supported alleles.")
            if issues:
                st.dataframe(pd.DataFrame(issues[:50], columns=["Line", "Issue"]), hide_index=True)
            return
        st.session_state["variant_workspace_results"] = (_analyze(queries, live, classifier), issues, live)

    if "variant_workspace_results" not in st.session_state:
        return
    rows, issues, analyzed_live = st.session_state["variant_workspace_results"]
    frame = pd.DataFrame(rows)
    st.caption(f"{len(rows)} variants · {'Public provider lookup' if analyzed_live else 'Bundled offline records'}")
    if issues:
        with st.expander(f"VCF parsing issues ({len(issues)}, showing up to 50)"):
            st.dataframe(pd.DataFrame(issues[:50], columns=["Line", "Issue"]), hide_index=True)
    if st.button("Clear batch"):
        del st.session_state["variant_workspace_results"]
        st.rerun()

    evidence, comparison, chromosomes, ml = st.tabs(["Evidence", "Compare variants", "Chromosome map", "ML predictions"])
    with evidence:
        st.caption(
            "ACMG-inspired evidence triage summarizes published assertions and population context. "
            "It assigns no ACMG/AMP criteria or clinical classifications."
        )
        st.dataframe(frame[EVIDENCE_COLUMNS], hide_index=True, width="stretch")
        st.markdown("[How ClinVar aggregates reported classifications](https://www.ncbi.nlm.nih.gov/clinvar/docs/clinsig/)")
    with comparison:
        if len(rows) < 2:
            st.info("Analyze at least two variants to compare them.")
        else:
            fields = EVIDENCE_COLUMNS[1:]
            labels = frame["Input"].tolist()
            left, right = st.columns(2)
            first = left.selectbox("First variant", labels)
            second = right.selectbox("Second variant", labels, index=1)
            if first == second:
                st.info("Select two different variants.")
            else:
                selected = frame.set_index("Input").loc[[first, second], fields].T
                st.dataframe(selected, width="stretch")
    with chromosomes:
        _render_chromosomes(frame)
    with ml:
        st.caption("Model estimates describe the predicted variant class. Inheritance probabilities are calculated separately.")
        st.dataframe(
            frame[ML_COLUMNS], hide_index=True, width="stretch",
            column_config={"ML class probability": st.column_config.NumberColumn(format="percent")},
        )

