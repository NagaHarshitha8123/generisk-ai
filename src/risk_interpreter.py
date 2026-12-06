"""
Evidence-Based Genetic Risk Interpretation Engine for GeneRisk AI.

Synthesizes variant annotations, ClinVar significance, ML classification,
family history, and Mendelian inheritance into a structured educational summary.
Explicitly separates variant pathogenicity from individual disease risk.
"""

from typing import Any, Dict, List, Optional


def interpret_genetic_evidence(
    variant_data: Optional[Dict[str, Any]] = None,
    ml_result: Optional[Dict[str, Any]] = None,
    family_history: Optional[List[Dict[str, Any]]] = None,
    mendelian_result: Optional[Dict[str, Any]] = None,
    known_zygosity: str = "Unknown",
) -> Dict[str, Any]:
    """Generate a structured educational evidence summary without fabricating risk percentages."""
    if not variant_data and not ml_result and not family_history and not mendelian_result:
        return {
            "status": "insufficient_evidence",
            "message": "Insufficient evidence: no variant annotation, ML result, family history, or inheritance calculation provided.",
        }

    # 1. Variant Pathogenicity (ClinVar + Annotation)
    variant_id = "Not specified"
    gene = "Not specified"
    clinvar_sig = "Not reported"
    diseases: List[str] = []

    if variant_data and variant_data.get("success"):
        variant_id = variant_data.get("variant_id", "Not specified")
        favor = variant_data.get("favor") or {}
        myv = variant_data.get("myvariant") or {}
        gene = favor.get("gene") or myv.get("gene") or variant_data.get("gene_symbol") or "Not specified"
        clinvar_sig = myv.get("clinical_significance") or "Not reported"
        diseases = myv.get("diseases") or []

    # 2. ML Model-Estimated Class Probability
    if ml_result and ml_result.get("status") == "ok":
        ml_summary = (
            f"{ml_result.get('predicted_label')} "
            f"(model-estimated class probability: {ml_result.get('pathogenic_probability', 0.0):.2%})"
        )
    else:
        ml_summary = "Insufficient computational features for ML classification."

    # 3. Family History Context
    fh_count = len(family_history) if family_history else 0
    affected_relatives = [
        r for r in (family_history or [])
        if str(r.get("affected_status", "")).lower() in ("affected", "carrier")
    ]
    if fh_count == 0:
        fh_summary = "No family medical history records provided."
    else:
        fh_summary = (
            f"{fh_count} family history record(s) logged; "
            f"{len(affected_relatives)} marked as Affected or Carrier. "
            "Note: Carrier status and genotypes are not inferred from family history alone."
        )

    # 4. Conditional Inheritance Probability
    if mendelian_result and mendelian_result.get("status") == "ok":
        pheno = mendelian_result.get("phenotype_probabilities", {})
        mendelian_summary = (
            f"Mode: {mendelian_result.get('mode')}. "
            f"Conditional affected probability: {pheno.get('affected_conditional', 0.0):.1%}, "
            f"carrier probability: {pheno.get('carrier_conditional', 0.0):.1%} "
            "(under complete penetrance and single-gene assumptions)."
        )
    else:
        mendelian_summary = "No complete Mendelian parental genotype calculation available."

    return {
        "status": "ok",
        "variant_id": variant_id,
        "gene": gene,
        "known_zygosity": known_zygosity,
        "variant_pathogenicity": {
            "clinvar_significance": clinvar_sig,
            "associated_conditions": diseases,
        },
        "ml_classification_summary": ml_summary,
        "family_history_summary": fh_summary,
        "conditional_inheritance_summary": mendelian_summary,
        "individual_disease_risk": (
            "Cannot be reliably determined by this educational prototype. "
            "Variant pathogenicity, ML class probability, and Mendelian inheritance "
            "probabilities do not equal personal clinical disease risk."
        ),
    }
