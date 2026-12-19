"""Vector PDF export for the synthetic GeneRisk AI workspace."""

from datetime import datetime, timezone
import math
import re
import uuid

from fpdf import FPDF, XPos, YPos

from src.pedigree import STATUSES, summarize_pedigree
from src.variant_workspace import clinical_evidence

NAVY = (15, 36, 57)
TEAL = (13, 105, 100)
MUTED = (81, 101, 117)
PALE = (236, 245, 244)
AFFECTED = (155, 41, 68)


def _text(value, default="Unavailable"):
    if value is None or value == "":
        return default
    if isinstance(value, dict):
        value = value.get("name") or value.get("clinical_significance")
    if isinstance(value, (tuple, list)):
        return "; ".join(dict.fromkeys(_text(item, "") for item in value if _text(item, ""))) or default
    if value is None:
        return default
    return str(value).translate(str.maketrans({"\u2013": "-", "\u2014": "-", "\u2212": "-", "\u00a0": " "})).encode(
        "latin-1", "replace"
    ).decode("latin-1")


def _percent(value, digits=1):
    return f"{value:.{digits}%}" if isinstance(value, (int, float)) and math.isfinite(value) else "Unavailable"


class GeneRiskPDF(FPDF):
    def __init__(self, report_id):
        super().__init__()
        self.report_id = report_id
        self.set_margins(15, 23, 15)
        self.set_auto_page_break(True, margin=17)

    def header(self):
        self.set_fill_color(*NAVY)
        self.rect(0, 0, self.w, 18, "F")
        self.set_xy(self.l_margin, 5)
        self.set_text_color(255, 255, 255)
        self.set_font("Helvetica", "B", 11)
        self.cell(self.epw / 2, 8, "GeneRisk AI")
        self.set_font("Helvetica", "", 9)
        self.cell(self.epw / 2, 8, _text(self.report_id), align="R")
        self.set_xy(self.l_margin, 23)

    def footer(self):
        self.set_y(-13)
        self.set_text_color(*MUTED)
        self.set_font("Helvetica", "", 8)
        self.cell(self.epw, 8, f"Educational research report   |   Page {self.page_no()}/{{nb}}", align="C")

    def section(self, title):
        if self.will_page_break(21):
            self.add_page()
        self.ln(3)
        self.set_fill_color(*PALE)
        self.set_text_color(*TEAL)
        self.set_font("Helvetica", "B", 11)
        self.cell(self.epw, 8, f"  {_text(title)}", fill=True, new_x=XPos.LMARGIN, new_y=YPos.NEXT)
        self.ln(2)

    def body(self, value, *, small=False, link=""):
        self.set_text_color(*(TEAL if link else NAVY))
        self.set_font("Helvetica", "U" if link else "", 8.5 if small else 9.5)
        self.multi_cell(self.epw, 5, _text(value), link=link, new_x=XPos.LMARGIN, new_y=YPos.NEXT)

    def field(self, label, value):
        if self.will_page_break(12):
            self.add_page()
        self.set_text_color(*MUTED)
        self.set_font("Helvetica", "B", 8)
        self.cell(self.epw, 4, _text(label), new_x=XPos.LMARGIN, new_y=YPos.NEXT)
        self.body(value)
        self.ln(1)


def _draw_pedigree(pdf, family):
    height = 55
    if pdf.will_page_break(height):
        pdf.add_page()
    start = pdf.get_y()
    x0 = pdf.l_margin + 17
    span = pdf.epw - 23
    positions = {}
    indices = {person["ID"]: index for index, person in enumerate(family, 1)}
    for generation in (1, 2, 3):
        members = [person for person in family if person["Generation"] == generation]
        y = start + generation * 14
        pdf.set_xy(pdf.l_margin, y - 3)
        pdf.set_font("Helvetica", "B", 8)
        pdf.set_text_color(*MUTED)
        pdf.cell(8, 6, ("I", "II", "III")[generation - 1])
        for index, person in enumerate(members):
            positions[person["ID"]] = (x0 + span * (index + 0.5) / len(members), y)
    pdf.set_draw_color(141, 159, 173)
    pdf.set_line_width(0.25)
    for child in family:
        x, y = positions[child["ID"]]
        for parent in (child["Parent 1"], child["Parent 2"]):
            if parent in positions:
                px, py = positions[parent]
                mid = (py + y) / 2
                pdf.line(px, py, px, mid)
                pdf.line(px, mid, x, mid)
                pdf.line(x, mid, x, y)
    colors = {"Affected": AFFECTED, "Unaffected": (255, 255, 255), "Unknown": (175, 191, 203)}
    for person in family:
        x, y = positions[person["ID"]]
        affected = person["Affected"]
        pdf.set_fill_color(*colors[affected])
        pdf.set_draw_color(*NAVY)
        if person["Sex"] == "Female":
            pdf.ellipse(x - 2.6, y - 2.6, 5.2, 5.2, "DF")
        elif person["Sex"] == "Male":
            pdf.rect(x - 2.5, y - 2.5, 5, 5, "DF")
        else:
            pdf.polygon([(x, y - 3), (x + 3, y), (x, y + 3), (x - 3, y)], style="DF")
        pdf.set_xy(x - 3, y - 2)
        pdf.set_font("Helvetica", "B", 6)
        pdf.set_text_color(*((255, 255, 255) if affected == "Affected" else NAVY))
        pdf.cell(6, 4, str(indices[person["ID"]]), align="C")
    pdf.set_xy(pdf.l_margin, start + height)
    pdf.body("Circle: female | Square: male | Diamond: unknown sex", small=True)
    pdf.body("Burgundy: affected | White: unaffected | Gray: unknown", small=True)
    for person in family:
        parents = ", ".join(str(indices[parent]) for parent in (person["Parent 1"], person["Parent 2"]) if parent in indices)
        pdf.body(
            f"{indices[person['ID']]}. {person['Name']} ({person['ID']}) | "
            f"{person['Affected']} | Genotype {person['Genotype']} | Parents: {parents or 'Unspecified'}",
            small=True,
        )


def _draw_contributions(pdf, contributions, uses_shap):
    rows = [
        item for item in contributions
        if isinstance(item.get("contribution"), (int, float)) and math.isfinite(item["contribution"])
    ][:10]
    if not rows:
        return
    pdf.field(
        "Local feature contributions",
        "SHAP values express shifts in calibrated probability relative to the training background."
        if uses_shap else "Signed model contributions are shown in model-score units.",
    )
    max_abs = max(abs(row["contribution"]) for row in rows) or 1
    for item in rows:
        if pdf.will_page_break(8):
            pdf.add_page()
        value = item["contribution"]
        pdf.set_x(pdf.l_margin)
        y = pdf.get_y()
        label_width = 53
        plot_width = pdf.epw - label_width - 30
        origin = pdf.l_margin + label_width + plot_width / 2
        extent = plot_width / 2 * abs(value) / max_abs
        pdf.set_font("Helvetica", "", 8)
        pdf.set_text_color(*NAVY)
        pdf.cell(label_width, 6, _text(str(item["feature"]).replace("_", " ")))
        pdf.set_fill_color(*(AFFECTED if value > 0 else TEAL))
        if extent:
            pdf.rect(origin if value > 0 else origin - extent, y + 1, extent, 4, "F")
        pdf.set_draw_color(*MUTED)
        pdf.line(origin, y, origin, y + 6)
        pdf.set_xy(pdf.l_margin + label_width + plot_width + 2, y)
        label = f"{value * 100:+.2f} pp" if uses_shap else f"{value:+.3f}"
        pdf.cell(28, 6, label, align="R", new_x=XPos.LMARGIN, new_y=YPos.NEXT)


def generate_pdf_report(
    patient=None,
    family_history=None,
    variant_data=None,
    ml_result=None,
    mendelian_result=None,
    parent_child_result=None,
    risk_summary=None,
    report_id=None,
    *,
    report_title=None,
    pedigree=None,
    contributions=None,
    uses_shap=False,
):
    """Generate an educational PDF from a snapshot of available results."""
    rid = report_id or f"GR-{uuid.uuid4().hex[:8].upper()}"
    title = report_title or "Genomic evidence report"
    pdf = GeneRiskPDF(rid)
    pdf.set_title(_text(title))
    pdf.set_author("GeneRisk AI")
    pdf.alias_nb_pages()
    pdf.add_page()
    pdf.set_text_color(*NAVY)
    pdf.set_font("Helvetica", "B", 23)
    pdf.multi_cell(pdf.epw, 11, _text(title), new_x=XPos.LMARGIN, new_y=YPos.NEXT)
    pdf.body(datetime.now(timezone.utc).strftime("Generated %d %B %Y at %H:%M UTC"), small=True)

    pdf.section("Synthetic patient profile")
    if patient:
        pdf.field("Synthetic patient", f"{_text(patient.get('display_name'))} ({_text(patient.get('patient_code'))})")
        pdf.field("Age / sex", f"{_text(patient.get('age'))} / {_text(patient.get('sex'))}")
        for key, label in (("medical_history", "Medical history"), ("known_conditions", "Known conditions")):
            if patient.get(key):
                pdf.field(label, patient[key])
    else:
        pdf.body("No synthetic patient selected.")

    pdf.section("Genetic evidence")
    data = variant_data or {}
    favor, myvariant, ensembl = (data.get(key) or {} for key in ("favor", "myvariant", "ensembl"))
    variant_id = data.get("variant_id")
    if data.get("success"):
        mapping = next(iter(ensembl.get("mappings") or []), {})
        reports = myvariant.get("clinical_reports") or []
        assertions = myvariant.get("clinical_significance")
        signals = (assertions if isinstance(assertions, list) else [assertions]) + [record.get("significance") for record in reports]
        evidence = clinical_evidence(signals)
        pdf.field("Variant", variant_id)
        pdf.field("Gene", favor.get("gene") or myvariant.get("gene") or data.get("gene_symbol"))
        pdf.field("Assembly and location", f"{_text(data.get('genome_assembly') or mapping.get('assembly'))} / {_text(mapping.get('location'))}")
        pdf.field("Annotation sources", [entry["source"] for entry in (favor, myvariant, ensembl) if entry.get("source")])
        pdf.field("Reported evidence category", evidence["classification"])
        pdf.field("ClinVar assertions", evidence["assertions"])
        if reports:
            pdf.field("Reported review status", [record.get("review") for record in reports])
        pdf.field("Reported conditions", myvariant.get("diseases"))
        pdf.field("gnomAD alternate-allele frequency", _percent(myvariant.get("allele_frequency"), 4))
        pdf.field("Consequence", myvariant.get("consequence") or ensembl.get("most_severe_consequence"))
        scores = (
            ("CADD PHRED", myvariant.get("cadd_score"), favor.get("cadd_phred")),
            ("PolyPhen-2 HDIV", myvariant.get("polyphen2_hdiv"), favor.get("polyphen2_hdiv_score")),
            ("SIFT", myvariant.get("sift_score"), favor.get("sift_score")),
        )
        for label, primary, fallback in scores:
            pdf.field(label, primary if primary is not None else fallback)
        pdf.body("Reported evidence categories organize source assertions for educational review. They do not assign ACMG/AMP codes.", small=True)
    else:
        pdf.body("No annotated variant was selected for this report.")

    pdf.section("Family history")
    for record in family_history or []:
        pdf.body(
            f"{_text(record.get('relative_type'))}: {_text(record.get('condition_name'))} | "
            f"Status: {_text(record.get('affected_status'), 'Unknown')} | "
            f"Carrier: {_text(record.get('carrier_status'), 'Unknown')} | Genotype: {_text(record.get('known_genotype'))}"
        )
    if not family_history:
        pdf.body("No family history records were available.")
    if pedigree and pedigree.get("family"):
        pdf.section("Three-generation pedigree")
        if pedigree.get("condition"):
            pdf.field("Condition tracked", pedigree["condition"])
        if pedigree.get("variant"):
            pdf.field("Autosomal variant tracked", pedigree["variant"])
        _draw_pedigree(pdf, pedigree["family"])
        status, checks = summarize_pedigree(pedigree["family"])
        pdf.body("Reported statuses: " + " | ".join(f"{key}: {status[key]}" for key in STATUSES), small=True)
        if pedigree.get("variant"):
            for check in checks:
                pdf.body(f"{check['Child']}: {check['Genotype check']} with recorded parents", small=True)
    else:
        pdf.body("A three-generation diagram is included when a linked pedigree has been saved.", small=True)

    pdf.section("Machine learning and explainability")
    if ml_result and ml_result.get("status") == "ok":
        pdf.field("Model", f"{_text(ml_result.get('selected_model'))} v{_text(ml_result.get('model_version'))}")
        pdf.field("Predicted variant class", ml_result.get("predicted_label"))
        pdf.field("Pathogenic-class probability", _percent(ml_result.get("pathogenic_probability"), 2))
        pdf.field("Missing model inputs", ml_result.get("missing_features") or "None")
        _draw_contributions(pdf, contributions or [], uses_shap)
    else:
        pdf.body("No model prediction was available for the selected variant.")
    if ml_result and ml_result.get("limitations"):
        pdf.field("Model limitations", ml_result["limitations"])
    pdf.body("The classifier estimates agreement with variant labels. Annotation coverage and shared predictor-label evidence can affect performance.", small=True)

    pdf.section("Conditional inheritance")
    if mendelian_result and mendelian_result.get("status") == "ok":
        pheno = mendelian_result.get("phenotype_probabilities") or {}
        pdf.field("Inheritance model", mendelian_result.get("mode"))
        for label, key in (("Affected", "affected_conditional"), ("Carrier", "carrier_conditional"), ("Unaffected", "unaffected_conditional")):
            pdf.field(f"Conditional {label.lower()} probability", _percent(pheno.get(key)))
        if mendelian_result.get("limitations"):
            pdf.field("Calculation assumptions", mendelian_result["limitations"])
    else:
        pdf.body("No conditional inheritance calculation was available.")
    if risk_summary and risk_summary.get("status") == "ok":
        pdf.field("Interpretation scope", risk_summary.get("individual_disease_risk"))

    if parent_child_result:
        pdf.section("Child Risk")
        for v in parent_child_result.get("variants", []):
            probs = v.get("child_probabilities") or {}
            pdf.field(
                f"{v.get('gene')} ({v.get('mode')})",
                f"{v.get('chrom')}:{v.get('pos')} {v.get('ref')}>{v.get('alt')} | "
                f"Affected: {_percent(probs.get('affected_conditional'))}, "
                f"Carrier: {_percent(probs.get('carrier_conditional'))}, "
                f"Unaffected: {_percent(probs.get('unaffected_conditional'))}",
            )
        for alert in parent_child_result.get("compound_heterozygosity", []):
            pdf.field(f"Compound het ({alert.get('gene')})", alert.get("note"))
        pdf.body("Educational only: conditional Mendelian probabilities assume complete penetrance and do not measure personal clinical risk.", small=True)

    pdf.section("Sources and educational scope")
    if favor:
        pdf.body("FAVOR functional annotations", link="https://docs.genohub.org/")
    if myvariant:
        pdf.body("MyVariant.info data sources", link="https://docs.myvariant.info/en/latest/doc/data_source.html")
        pdf.body("ClinVar classification and review guidance", link="https://www.ncbi.nlm.nih.gov/clinvar/docs/clinsig/")
        pdf.body("gnomAD population frequency resource", link="https://gnomad.broadinstitute.org/")
    if ensembl:
        pdf.body("Ensembl REST variation resource", link="https://rest.ensembl.org/documentation/info/variation_id")
    if isinstance(variant_id, str) and re.fullmatch(r"rs[0-9]+", variant_id, re.IGNORECASE):
        pdf.body(f"NCBI dbSNP reference record {variant_id}", link=f"https://www.ncbi.nlm.nih.gov/snp/{variant_id}")
    pdf.body("Grimm et al. on circularity in variant prediction", link="https://onlinelibrary.wiley.com/doi/10.1002/humu.22768")
    pdf.body("This educational report uses synthetic patient records. Clinical evidence, ML estimates and conditional inheritance answer different questions. Personal disease risk requires individual clinical assessment.")
    return bytes(pdf.output())
