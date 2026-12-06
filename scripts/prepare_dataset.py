"""
Reproducible dataset acquisition and preprocessing pipeline for GeneRisk AI.

Fetches real ClinVar-annotated human genetic variants from MyVariant.info
(public API, no authentication required), extracts computational features
(CADD, PolyPhen2 HDIV/HVAR, SIFT, gnomAD AF, consequence), and saves a
cleaned binary classification dataset to data/training_variants.csv.
"""

import os
from datetime import datetime, timezone
from typing import Any, Dict, List, Optional
import pandas as pd
import requests

MYVARIANT_QUERY_URL = "https://myvariant.info/v1/query"

GENES = [
    "BRCA1", "BRCA2", "TP53", "CFTR", "HBB", "APOE", "LDLR", "MTHFR",
    "F5", "HFE", "PAH", "MLH1", "MSH2", "APC", "PTEN", "RB1", "NF1",
    "SCN5A", "MYH7", "GBA", "ATM", "CHEK2", "PALB2", "VHL",
]

FIELDS = ",".join([
    "dbsnp.rsid",
    "clinvar.clinical_significance",
    "clinvar.rcv.clinical_significance",
    "clinvar.variant_id",
    "cadd.phred",
    "cadd.consequence",
    "cadd.gene.genename",
    "dbnsfp.polyphen2.hdiv.score",
    "dbnsfp.polyphen2.hvar.score",
    "dbnsfp.sift.score",
    "dbnsfp.gnomad_exomes.af",
    "vcf",
])


def _first_numeric(val: Any) -> Optional[float]:
    """Extract a single float from a scalar or list."""
    if val is None:
        return None
    if isinstance(val, list):
        nums = [float(x) for x in val if x is not None and str(x).replace(".", "", 1).replace("-", "", 1).isdigit()]
        return nums[0] if nums else None
    try:
        return float(val)
    except (TypeError, ValueError):
        return None


def _normalize_label(raw_sig: Any) -> Optional[int]:
    """Map ClinVar clinical_significance to binary label (1=Pathogenic, 0=Benign).

    Excludes VUS, conflicting interpretations, and mixed/unsupported labels.
    """
    if raw_sig is None:
        return None
    if isinstance(raw_sig, list):
        text = " ".join(str(x).lower() for x in raw_sig)
    else:
        text = str(raw_sig).lower()

    if any(bad in text for bad in ("uncertain", "conflicting", "vus", "drug", "risk")):
        return None

    has_path = "pathogenic" in text
    has_benign = "benign" in text
    if has_path and not has_benign:
        return 1
    if has_benign and not has_path:
        return 0
    return None


_SESSION = requests.Session()


def fetch_variants_for_gene(gene: str, sig_query: str, size: int = 40) -> List[Dict[str, Any]]:
    params = {
        "q": f"cadd.gene.genename:{gene} AND {sig_query}",
        "fields": FIELDS,
        "size": size,
    }
    for attempt in range(2):
        try:
            resp = _SESSION.get(MYVARIANT_QUERY_URL, params=params, timeout=20)
            if resp.status_code == 200:
                return resp.json().get("hits", [])
            return []
        except requests.RequestException:
            if attempt == 1:
                return []
    return []


def build_dataset(output_csv: str = "data/training_variants.csv") -> pd.DataFrame:
    rows: List[Dict[str, Any]] = []

    for gene in GENES:
        for sig_query in (
            'clinvar.rcv.clinical_significance:("Pathogenic" OR "Likely pathogenic")',
            'clinvar.rcv.clinical_significance:("Benign" OR "Likely benign")',
        ):
            hits = fetch_variants_for_gene(gene, sig_query, size=40)
            for hit in hits:
                clinvar = hit.get("clinvar", {})
                raw_sig = clinvar.get("clinical_significance")
                if raw_sig is None:
                    rcv = clinvar.get("rcv")
                    if isinstance(rcv, list):
                        raw_sig = [r.get("clinical_significance") for r in rcv if isinstance(r, dict) and r.get("clinical_significance")]
                    elif isinstance(rcv, dict):
                        raw_sig = rcv.get("clinical_significance")
                label = _normalize_label(raw_sig)
                if label is None:
                    continue

                rsid = hit.get("dbsnp", {}).get("rsid")
                variant_id = rsid or hit.get("_id")
                if not variant_id:
                    continue

                cadd = hit.get("cadd", {})
                dbnsfp = hit.get("dbnsfp", {})
                vcf = hit.get("vcf", {})

                cadd_phred = _first_numeric(cadd.get("phred"))
                pp2_hdiv = _first_numeric(dbnsfp.get("polyphen2", {}).get("hdiv", {}).get("score"))
                pp2_hvar = _first_numeric(dbnsfp.get("polyphen2", {}).get("hvar", {}).get("score"))
                sift = _first_numeric(dbnsfp.get("sift", {}).get("score"))
                af = _first_numeric(dbnsfp.get("gnomad_exomes", {}).get("af"))

                consequence = cadd.get("consequence")
                if isinstance(consequence, list):
                    consequence = consequence[0] if consequence else "unknown"
                consequence = str(consequence or "unknown").lower()

                # Require at least one computational score
                if all(v is None for v in (cadd_phred, pp2_hdiv, pp2_hvar, sift)):
                    continue

                rows.append({
                    "variant_id": variant_id,
                    "gene": gene,
                    "ref": vcf.get("ref"),
                    "alt": vcf.get("alt"),
                    "genome_assembly": "GRCh38",
                    "cadd_phred": cadd_phred,
                    "polyphen2_hdiv": pp2_hdiv,
                    "polyphen2_hvar": pp2_hvar,
                    "sift_score": sift,
                    "allele_frequency": af,
                    "consequence": consequence,
                    "label": label,
                })

    df = pd.DataFrame(rows)
    if df.empty:
        raise RuntimeError("No variants retrieved from MyVariant.info.")

    df = df.drop_duplicates(subset=["variant_id"]).reset_index(drop=True)
    os.makedirs(os.path.dirname(os.path.abspath(output_csv)), exist_ok=True)
    df.to_csv(output_csv, index=False)
    print(f"[{datetime.now(timezone.utc).isoformat()}] Saved {len(df)} unique variants to {output_csv}")
    print("Class distribution:\n", df["label"].value_counts().to_dict())
    return df


if __name__ == "__main__":
    build_dataset()
