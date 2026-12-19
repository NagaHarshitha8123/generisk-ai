"""Parental carrier and offspring risk analysis using Mendelian inheritance."""

import json
import os
from typing import Any, Dict, List, Optional
from src.mendelian import calculate_mendelian_inheritance

DEFAULT_GENE_INHERITANCE_PATH = os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "data",
    "gene_inheritance.json",
)

MODE_MAP = {
    "AD": "autosomal_dominant",
    "AR": "autosomal_recessive",
    "XLR": "x_linked_recessive",
    "XLD": "x_linked_dominant",
}


def load_gene_inheritance(path: str = DEFAULT_GENE_INHERITANCE_PATH) -> Dict[str, Dict[str, str]]:
    with open(path, "r", encoding="utf-8") as f:
        return json.load(f)


def _gt_to_autosomal(gt: str, mode: str) -> str:
    """Convert VCF GT (0/0, 0/1, 1/1) to Mendelian autosomal notation."""
    norm = gt.replace("|", "/")
    if norm == "0/0":
        return "aa" if mode == "autosomal_dominant" else "AA"
    if norm in ("0/1", "1/0"):
        return "Aa"
    if norm == "1/1":
        return "AA" if mode == "autosomal_dominant" else "aa"
    return "Unknown"


def _gt_to_x_mother(gt: str, mode: str) -> str:
    norm = gt.replace("|", "/")
    if mode == "x_linked_recessive":
        # A = normal, a = recessive disease allele
        return {"0/0": "X^A X^A", "0/1": "X^A X^a", "1/0": "X^A X^a", "1/1": "X^a X^a"}.get(norm, "Unknown")
    # x_linked_dominant: A = dominant disease allele, a = normal
    return {"0/0": "X^a X^a", "0/1": "X^A X^a", "1/0": "X^A X^a", "1/1": "X^A X^A"}.get(norm, "Unknown")


def _gt_to_x_father(gt: str, mode: str) -> str:
    norm = gt.replace("|", "/")
    if mode == "x_linked_recessive":
        return {"0/0": "X^A Y", "0/1": "X^a Y", "1/0": "X^a Y", "1/1": "X^a Y"}.get(norm, "Unknown")
    return {"0/0": "X^a Y", "0/1": "X^A Y", "1/0": "X^A Y", "1/1": "X^A Y"}.get(norm, "Unknown")


def _x_linked_sex_breakdown(mendelian_res: Dict[str, Any], mode: str) -> Dict[str, Dict[str, float]]:
    geno = mendelian_res.get("genotype_probabilities", {})
    if mode == "x_linked_recessive":
        son_aff = geno.get("X^a Y", 0.0) * 2.0
        son_unaff = geno.get("X^A Y", 0.0) * 2.0
        dau_aff = geno.get("X^a X^a", 0.0) * 2.0
        dau_car = geno.get("X^A X^a", 0.0) * 2.0
        dau_unaff = geno.get("X^A X^A", 0.0) * 2.0
    else:
        son_aff = geno.get("X^A Y", 0.0) * 2.0
        son_unaff = geno.get("X^a Y", 0.0) * 2.0
        dau_aff = (geno.get("X^A X^A", 0.0) + geno.get("X^A X^a", 0.0)) * 2.0
        dau_car = 0.0
        dau_unaff = geno.get("X^a X^a", 0.0) * 2.0
    return {
        "son": {"affected": round(son_aff, 4), "carrier": 0.0, "unaffected": round(son_unaff, 4)},
        "daughter": {"affected": round(dau_aff, 4), "carrier": round(dau_car, 4), "unaffected": round(dau_unaff, 4)},
    }


def _variant_key(v: Dict[str, Any]) -> tuple:
    return (str(v.get("chrom", "")).upper(), int(v.get("pos", 0)), str(v.get("ref", "")).upper(), str(v.get("alt", "")).upper())


def _is_carrier_or_affected(gt: str) -> bool:
    norm = gt.replace("|", "/")
    return norm in ("0/1", "1/0", "1/1")


def analyze_parental_variants(
    parent1_variants: List[Dict[str, Any]],
    parent2_variants: List[Dict[str, Any]],
    gene_inheritance: Optional[Dict[str, Dict[str, str]]] = None,
) -> Dict[str, Any]:
    """Compare two parent variant lists, compute Mendelian offspring probabilities, and flag compound het."""
    gene_db = gene_inheritance if gene_inheritance is not None else load_gene_inheritance()
    p1_map = {_variant_key(v): v for v in parent1_variants}
    p2_map = {_variant_key(v): v for v in parent2_variants}
    all_keys = list(dict.fromkeys(list(p1_map.keys()) + list(p2_map.keys())))

    variant_results = []
    for key in all_keys:
        v1 = p1_map.get(key)
        v2 = p2_map.get(key)
        ref_v = v1 or v2
        gene = str(ref_v.get("gene", "")).upper()
        gene_info = gene_db.get(gene)
        if not gene_info:
            continue

        short_mode = gene_info["mode"]
        mode = MODE_MAP[short_mode]
        gt1 = (v1 or {}).get("genotype", "0/0")
        gt2 = (v2 or {}).get("genotype", "0/0")

        if mode in ("autosomal_dominant", "autosomal_recessive"):
            m_gt1 = _gt_to_autosomal(gt1, mode)
            m_gt2 = _gt_to_autosomal(gt2, mode)
            mend = calculate_mendelian_inheritance(mode, m_gt1, m_gt2)
            sex_breakdown = None
        else:
            m_gt1 = _gt_to_x_mother(gt1, mode)
            m_gt2 = _gt_to_x_father(gt2, mode)
            mend = calculate_mendelian_inheritance(mode, m_gt1, m_gt2)
            sex_breakdown = _x_linked_sex_breakdown(mend, mode) if mend.get("status") == "ok" else None

        entry: Dict[str, Any] = {
            "chrom": key[0],
            "pos": key[1],
            "ref": key[2],
            "alt": key[3],
            "gene": gene,
            "mode": short_mode,
            "parent1_genotype": gt1,
            "parent2_genotype": gt2,
            "status": mend.get("status"),
            "child_probabilities": mend.get("phenotype_probabilities"),
        }
        if sex_breakdown is not None:
            entry["x_linked_breakdown"] = sex_breakdown
        variant_results.append(entry)

    # Compound heterozygosity check for AR genes
    compound_het_alerts = []
    ar_genes = {g for g, info in gene_db.items() if info.get("mode") == "AR"}
    for gene in sorted(ar_genes):
        p1_vars = {_variant_key(v) for v in parent1_variants if str(v.get("gene", "")).upper() == gene and _is_carrier_or_affected(v.get("genotype", "0/0"))}
        p2_vars = {_variant_key(v) for v in parent2_variants if str(v.get("gene", "")).upper() == gene and _is_carrier_or_affected(v.get("genotype", "0/0"))}
        if p1_vars and p2_vars and (p1_vars != p2_vars) and (p1_vars - p2_vars) and (p2_vars - p1_vars):
            compound_het_alerts.append({
                "gene": gene,
                "mode": "AR",
                "affected_risk": 0.25,
                "note": f"Each parent carries a different variant in AR gene {gene}; 25% conditional affected risk (compound heterozygosity).",
            })

    return {
        "variants": variant_results,
        "compound_heterozygosity": compound_het_alerts,
    }
