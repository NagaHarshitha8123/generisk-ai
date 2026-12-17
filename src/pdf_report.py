"""
PDF Report Generator for GeneRisk AI (educational prototype).

Generates structured, downloadable PDF genetic analysis reports using fpdf2
with headers, footers, page numbers, and explicit non-clinical disclaimers.
"""

from datetime import datetime, timezone
import uuid
from typing import Any, Dict, List, Optional
from fpdf import FPDF


def _safe_text(val: Any, default: str = "N/A") -> str:
    if val is None or val == "":
        return default
    # Replace non-latin1 characters for standard Helvetica/Arial PDF fonts
    return str(val).encode("latin-1", "replace").decode("latin-1")


class GeneRiskPDF(FPDF):
    def __init__(self, report_id: str):
        super().__init__()
        self.report_id = report_id

    def header(self) -> None:
        self.set_fill_color(15, 39, 68)  # Navy blue #0F2744
        self.rect(0, 0, 210, 18, "F")
        self.set_text_color(255, 255, 255)
        self.set_font("Helvetica", "B", 12)
        self.set_y(5)
        self.cell(0, 8, "GeneRisk AI - Educational Genetic Analysis Report", align="L")
        self.set_font("Helvetica", "", 9)
        self.cell(0, 8, f"Report ID: {self.report_id}", align="R")
        self.ln(16)

    def footer(self) -> None:
        self.set_y(-15)
        self.set_font("Helvetica", "I", 8)
        self.set_text_color(100, 110, 120)
        self.cell(
            0,
            10,
            f"Educational Prototype Only - Not for Clinical Diagnosis | Page {self.page_no()}/{{nb}}",
            align="C",
        )


def generate_pdf_report(
    patient: Optional[Dict[str, Any]] = None,
    family_history: Optional[List[Dict[str, Any]]] = None,
    variant_data: Optional[Dict[str, Any]] = None,
    ml_result: Optional[Dict[str, Any]] = None,
    mendelian_result: Optional[Dict[str, Any]] = None,
    risk_summary: Optional[Dict[str, Any]] = None,
    report_id: Optional[str] = None,
) -> bytes:
    """Generate a PDF report as bytes from available GeneRisk AI results."""
    rid = report_id or f"GR-{uuid.uuid4().hex[:8].upper()}"
    pdf = GeneRiskPDF(rid)
    pdf.alias_nb_pages()
    pdf.set_auto_page_break(auto=True, margin=18)
    pdf.add_page()

    def section_title(title: str) -> None:
        pdf.set_x(10)
        pdf.set_font("Helvetica", "B", 11)
        pdf.set_text_color(13, 115, 119)  # Teal #0D7377
        pdf.cell(190, 8, _safe_text(title), ln=True)
        pdf.set_draw_color(13, 115, 119)
        pdf.line(10, pdf.get_y(), 200, pdf.get_y())
        pdf.ln(2)
        pdf.set_x(10)
        pdf.set_text_color(30, 40, 50)
        pdf.set_font("Helvetica", "", 9.5)

    def kv(label: str, value: Any) -> None:
        pdf.set_x(10)
        pdf.set_font("Helvetica", "B", 9.5)
        pdf.cell(55, 6, _safe_text(label) + ":", border=0)
        pdf.set_font("Helvetica", "", 9.5)
        pdf.multi_cell(135, 6, _safe_text(value))

    # Metadata
    kv("Generated (UTC)", datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M:%S UTC"))
    kv("Report ID", rid)
    pdf.ln(2)

    # 1. Synthetic Patient Details
    section_title("1. Synthetic Patient Profile (Demonstration Record)")
    if patient:
        kv("Patient Code", patient.get("patient_code"))
        kv("Synthetic Name", patient.get("display_name"))
        kv("Age / Sex", f"{_safe_text(patient.get('age'))} / {_safe_text(patient.get('sex'))}")
        kv("Medical History", patient.get("medical_history"))
        kv("Known Conditions", patient.get("known_conditions"))
    else:
        pdf.multi_cell(0, 6, "No synthetic patient record selected.")
    pdf.ln(2)

    # 2. Family History
    section_title("2. Family Medical History Summary")
    if family_history:
        for r in family_history[:10]:
            line = (
                f"- {r.get('relative_type')}: {r.get('condition_name')} "
                f"(Status: {r.get('affected_status')}, Carrier: {r.get('carrier_status', 'Unknown')}, "
                f"Genotype: {r.get('known_genotype') or 'N/A'})"
            )
            pdf.set_x(10)
            pdf.multi_cell(190, 5.5, _safe_text(line))
    else:
        pdf.multi_cell(0, 6, "No family history records provided.")
    pdf.ln(2)

    # 3. Variant & ClinVar Information
    section_title("3. Genetic Variant & ClinVar Annotation")
    if variant_data and variant_data.get("success"):
        favor = variant_data.get("favor") or {}
        myv = variant_data.get("myvariant") or {}
        ens = variant_data.get("ensembl") or {}
        assembly = variant_data.get("genome_assembly") or (
            ens["mappings"][0].get("assembly") if ens.get("mappings") else "GRCh38"
        )
        kv("Variant ID", variant_data.get("variant_id"))
        kv("Gene", favor.get("gene") or myv.get("gene") or variant_data.get("gene_symbol"))
        kv("Genome Assembly", assembly)
        kv("Data Source", favor.get("source") or myv.get("source") or "Public APIs")
        kv("ClinVar Significance", myv.get("clinical_significance"))
        kv("Associated Diseases", ", ".join(myv.get("diseases") or []) or "None reported")
        kv("CADD PHRED", favor.get("cadd_phred"))
        kv("PolyPhen2 HDIV", favor.get("polyphen2_hdiv_score"))
        kv("SIFT Score", favor.get("sift_score"))
    else:
        pdf.multi_cell(0, 6, "No genetic variant analysis data available.")
    pdf.ln(2)

    # 4. ML Classification & XAI
    section_title("4. Machine Learning Variant Classification")
    if ml_result and ml_result.get("status") == "ok":
        kv("Selected Model", f"{ml_result.get('selected_model')} (v{ml_result.get('model_version')})")
        kv("Predicted Class", ml_result.get("predicted_label"))
        kv("Model Pathogenic Prob.", f"{ml_result.get('pathogenic_probability', 0.0):.2%}")
        kv("Missing Features", ", ".join(ml_result.get("missing_features") or []) or "None")
    else:
        pdf.multi_cell(0, 6, "Insufficient computational features for ML classification.")
    pdf.ln(2)

    # 5. Mendelian Inheritance & Evidence Interpretation
    section_title("5. Mendelian Inheritance & Evidence Interpretation")
    if mendelian_result and mendelian_result.get("status") == "ok":
        pheno = mendelian_result.get("phenotype_probabilities", {})
        kv("Inheritance Mode", mendelian_result.get("mode"))
        kv("Conditional Affected", f"{pheno.get('affected_conditional', 0.0):.1%}")
        kv("Conditional Carrier", f"{pheno.get('carrier_conditional', 0.0):.1%}")
    else:
        pdf.multi_cell(0, 6, "No Mendelian calculation performed.")

    if risk_summary and risk_summary.get("status") == "ok":
        kv("Individual Disease Risk", risk_summary.get("individual_disease_risk"))
    pdf.ln(2)

    # 6. Disclaimer & References
    section_title("6. Limitations, References & Educational Disclaimer")
    pdf.multi_cell(
        0,
        5.5,
        "DISCLAIMER: GeneRisk AI is an educational research prototype, NOT a clinically validated "
        "diagnostic or personal disease-risk prediction system. Model-estimated class probabilities "
        "reflect variant pathogenicity classification, not personal disease risk. "
        "References: FAVOR (api.genohub.org), MyVariant.info / ClinVar (myvariant.info), Ensembl (rest.ensembl.org).",
    )

    return bytes(pdf.output())
