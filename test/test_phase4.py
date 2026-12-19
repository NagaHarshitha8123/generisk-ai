"""Phase 4 unit tests: PDF report generation, report persistence, and offline workflow."""

import tempfile
from pathlib import Path
from src.database import GeneRiskDatabase
from src.mendelian import calculate_mendelian_inheritance
from src.ml_classifier import VariantMLClassifier, extract_features_from_combined
from src.offline_data import get_offline_variant, seed_synthetic_patients
from src.pdf_report import generate_pdf_report
from src.pdf_report import GeneRiskPDF
from src.pedigree import pedigree_template
from src.risk_interpreter import interpret_genetic_evidence


def test_pdf_report_generation_full_and_minimal():
    # Minimal / missing analysis info should still produce a valid PDF
    pdf_min = generate_pdf_report()
    assert pdf_min.startswith(b"%PDF-")
    assert len(pdf_min) > 500

    # Full offline workflow PDF
    with tempfile.TemporaryDirectory(dir=".", ignore_cleanup_errors=True) as tmp_dir:
        db = GeneRiskDatabase(str(Path(tmp_dir) / "p4.db"))
        seed_synthetic_patients(db)
        patient = db.list_patients()[0]
        fh = db.get_family_history(patient["id"])
        variant = get_offline_variant("rs80357906")
        clf = VariantMLClassifier()
        ml_res = clf.predict_variant(extract_features_from_combined(variant))
        mend = calculate_mendelian_inheritance("autosomal_dominant", "Aa", "aa")
        risk = interpret_genetic_evidence(variant, ml_res, fh, mend, "Heterozygous")

        pdf_full = generate_pdf_report(
            patient=patient,
            family_history=fh,
            variant_data=variant,
            ml_result=ml_res,
            mendelian_result=mend,
            risk_summary=risk,
            report_id="GR-TEST0001",
        )
        assert pdf_full.startswith(b"%PDF-")
        assert len(pdf_full) > 1000

        rid = db.create_report(patient["id"], "Test Report", "PDF", "Summary")
        assert rid > 0
        assert len(db.list_reports(patient["id"])) == 1


def test_research_report_embeds_pedigree_explanations_and_sources(monkeypatch):
    original = GeneRiskPDF.__init__

    def uncompressed(report, report_id):
        original(report, report_id)
        report.set_compression(False)

    monkeypatch.setattr(GeneRiskPDF, "__init__", uncompressed)
    pdf = generate_pdf_report(
        report_title="Synthetic research review",
        variant_data=get_offline_variant("rs334"),
        pedigree={"family": pedigree_template(), "condition": "Synthetic trait", "variant": "rs334"},
        ml_result={"status": "ok", "selected_model": "Fixture model", "model_version": "2.0",
                   "predicted_label": "Pathogenic class", "pathogenic_probability": 0.72,
                   "limitations": "Fixture model limitation"},
        contributions=[{"feature": "cadd_phred", "contribution": 0.10}],
        uses_shap=True,
    )
    for marker in (
        b"Synthetic research review", b"Three-generation pedigree", b"Grandparent 1",
        b"Local feature contributions", b"+10.00 pp", b"Fixture model limitation",
        b"https://www.ncbi.nlm.nih.gov/clinvar/docs/clinsig/",
    ):
        assert marker in pdf
    assert b" l " in pdf
