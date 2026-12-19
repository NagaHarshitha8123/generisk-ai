"""Build development and separately queried ClinVar benchmark cohorts."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import re
import sys

import pandas as pd
import requests

if not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from src.api_client import dbnsfp_scores, extract_population_frequency, first_numeric as _first_numeric

QUERY_URL = "https://myvariant.info/v1/query"
GENES = (
    "BRCA1", "BRCA2", "TP53", "CFTR", "HBB", "APOE", "LDLR", "MTHFR",
    "F5", "HFE", "PAH", "MLH1", "MSH2", "APC", "PTEN", "RB1", "NF1",
    "SCN5A", "MYH7", "GBA", "ATM", "CHEK2", "PALB2", "VHL",
)
BENCHMARK_GENES = ("ABCA4", "COL1A1", "COL2A1", "DMD", "FBN1", "KCNQ1", "PKD1", "RYR1", "TSC2", "USH2A")
FIELDS = ",".join((
    "dbsnp.rsid", "clinvar.allele_id", "clinvar.gene.symbol",
    "clinvar.rcv.clinical_significance", "clinvar.rcv.review_status",
    "cadd.phred", "cadd.consequence", "dbnsfp.polyphen2.hdiv.score",
    "dbnsfp.polyphen2.hvar.score", "dbnsfp.sift.score",
    "gnomad_exome.af.af", "gnomad_genome.af.af", "vcf.ref", "vcf.alt",
))
SIGNIFICANCES = {"benign": 0, "likely benign": 0, "pathogenic": 1, "likely pathogenic": 1}
REVIEWED = {
    "criteria provided, single submitter",
    "criteria provided, multiple submitters, no conflicts",
    "reviewed by expert panel",
    "practice guideline",
}
UNINFORMATIVE = {"not provided", "no assertion provided", "not specified"}


def _normalize_label(raw_sig):
    values = raw_sig if isinstance(raw_sig, list) else [raw_sig]
    terms = {
        term.strip().lower()
        for value in values if isinstance(value, str)
        for term in re.split(r"[/;]", value)
    } - UNINFORMATIVE
    if not terms or terms - SIGNIFICANCES.keys():
        return None
    labels = {SIGNIFICANCES[term] for term in terms}
    return labels.pop() if len(labels) == 1 else None


def fetch_variants_for_gene(gene, sig_query, size=120):
    response = requests.get(
        QUERY_URL,
        params={"q": f"clinvar.gene.symbol:{gene} AND {sig_query}", "fields": FIELDS, "size": size},
        timeout=30,
    )
    response.raise_for_status()
    return response.json()["hits"]


def _row_from_hit(hit, gene):
    clinvar = hit.get("clinvar") or {}
    annotated_genes = clinvar.get("gene") or {}
    if not isinstance(annotated_genes, dict) or annotated_genes.get("symbol") != gene:
        return None
    records = clinvar.get("rcv") or []
    if isinstance(records, dict):
        records = [records]
    if not any(record.get("review_status") in REVIEWED for record in records):
        return None
    label = _normalize_label([record.get("clinical_significance") for record in records])
    allele = hit.get("_id")
    if label is None or not isinstance(allele, str) or not allele.startswith("chr") or not clinvar.get("allele_id"):
        return None

    cadd = hit.get("cadd") or {}
    ref = (hit.get("vcf") or {}).get("ref")
    alt = (hit.get("vcf") or {}).get("alt")
    if not isinstance(ref, str) or not isinstance(alt, str) or ref == alt:
        return None
    consequence = cadd.get("consequence")
    if isinstance(consequence, list):
        consequence = consequence[0] if consequence else None
    rsid = (hit.get("dbsnp") or {}).get("rsid")
    return {
        "variant_id": allele,
        "clinvar_allele_id": str(clinvar["allele_id"]),
        "rsid": rsid if isinstance(rsid, str) else None,
        "gene": gene,
        "ref": ref,
        "alt": alt,
        "genome_assembly": "GRCh37",
        "cadd_phred": _first_numeric(cadd.get("phred")),
        **dbnsfp_scores(hit),
        "allele_frequency": extract_population_frequency(hit),
        "consequence": str(consequence or "unknown").lower(),
        "label": label,
    }


def build_dataset(output_csv="data/training_variants.csv", genes=GENES, size=120):
    queries = [
        (gene, f'clinvar.rcv.clinical_significance:("{term}" OR "Likely {term.lower()}")')
        for gene in genes for term in ("Pathogenic", "Benign")
    ]
    with ThreadPoolExecutor(max_workers=4) as pool:
        responses = list(pool.map(lambda query: fetch_variants_for_gene(*query, size=size), queries))
    rows = [
        row for (gene, _), hits in zip(queries, responses)
        for hit in hits if (row := _row_from_hit(hit, gene)) is not None
    ]
    df = pd.DataFrame(rows)
    if df.empty:
        raise ValueError("No variants met the cohort inclusion rules.")
    for key in ("variant_id", "clinvar_allele_id", "rsid"):
        grouped = df.groupby(key)
        conflicts = grouped["label"].transform("nunique").gt(1) | grouped["gene"].transform("nunique").gt(1)
        df = df.loc[~conflicts]
    df = df.drop_duplicates("variant_id").drop_duplicates("clinvar_allele_id").reset_index(drop=True)
    output = Path(output_csv)
    output.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(output, index=False)
    print(f"{output}: {len(df)} variants, {df.gene.nunique()} genes, label counts {df.label.value_counts().to_dict()}, observed AF {df.allele_frequency.notna().sum()}")
    return df


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--development", default="data/training_variants_v2.csv")
    parser.add_argument("--benchmark", default="data/benchmark_variants_v2.csv")
    args = parser.parse_args()
    build_dataset(args.development)
    build_dataset(args.benchmark, BENCHMARK_GENES)
