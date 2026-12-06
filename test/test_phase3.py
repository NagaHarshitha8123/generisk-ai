"""Phase 3 unit tests: Mendelian calculator, risk interpreter, and DB migrations."""

import tempfile
from pathlib import Path
from src.database import GeneRiskDatabase
from src.mendelian import calculate_mendelian_inheritance
from src.risk_interpreter import interpret_genetic_evidence


def test_mendelian_all_modes_and_punnett():
    # Autosomal recessive: Aa x Aa -> 25% affected, 50% carrier, 25% unaffected
    ar = calculate_mendelian_inheritance("autosomal_recessive", "Aa", "Aa")
    assert ar["status"] == "ok"
    assert len(ar["punnett_square"]) == 2
    assert ar["phenotype_probabilities"]["affected_conditional"] == 0.25
    assert ar["phenotype_probabilities"]["carrier_conditional"] == 0.50

    # Autosomal dominant: Aa x aa -> 50% affected
    ad = calculate_mendelian_inheritance("autosomal_dominant", "Aa", "aa")
    assert ad["status"] == "ok"
    assert ad["phenotype_probabilities"]["affected_conditional"] == 0.50

    # X-linked recessive: X^A X^a x X^A Y -> 25% affected (X^a Y), 25% carrier (X^A X^a)
    xlr = calculate_mendelian_inheritance("x_linked_recessive", "X^A X^a", "X^A Y")
    assert xlr["status"] == "ok"
    assert xlr["phenotype_probabilities"]["affected_conditional"] == 0.25
    assert xlr["phenotype_probabilities"]["carrier_conditional"] == 0.25

    # X-linked dominant: X^A X^a x X^a Y -> 50% affected
    xld = calculate_mendelian_inheritance("x_linked_dominant", "X^A X^a", "X^a Y")
    assert xld["status"] == "ok"
    assert xld["phenotype_probabilities"]["affected_conditional"] == 0.50


def test_mendelian_unknown_and_invalid_genotypes():
    unk = calculate_mendelian_inheritance("autosomal_recessive", "Unknown", "Aa")
    assert unk["status"] == "insufficient_information"

    inv = calculate_mendelian_inheritance("autosomal_recessive", "ZZ", "Aa")
    assert inv["status"] == "insufficient_information"

    bad_mode = calculate_mendelian_inheritance("polygenic", "Aa", "Aa")
    assert bad_mode["status"] == "insufficient_information"


def test_risk_interpreter_and_missing_evidence():
    insuff = interpret_genetic_evidence()
    assert insuff["status"] == "insufficient_evidence"

    summary = interpret_genetic_evidence(
        variant_data={"success": True, "variant_id": "rs334", "gene_symbol": "HBB", "myvariant": {"clinical_significance": "Pathogenic", "diseases": ["Sickle cell anemia"]}},
        ml_result={"status": "ok", "predicted_label": "Pathogenic / Likely Pathogenic", "pathogenic_probability": 0.95},
        family_history=[{"relative_type": "Sibling", "affected_status": "Carrier"}],
        mendelian_result=calculate_mendelian_inheritance("autosomal_recessive", "Aa", "Aa"),
        known_zygosity="Heterozygous",
    )
    assert summary["status"] == "ok"
    assert "Cannot be reliably determined" in summary["individual_disease_risk"]


def test_phase3_database_migrations_and_history():
    with tempfile.TemporaryDirectory(dir=".", ignore_cleanup_errors=True) as tmp_dir:
        db = GeneRiskDatabase(str(Path(tmp_dir) / "phase3.db"))
        pid = db.create_patient(
            "DEMO-P3",
            "Synthetic P3",
            age=40,
            sex="Female",
            medical_history="None",
            known_conditions="BRCA1 carrier",
            previous_genetic_tests="Panel 2024",
        )
        p = db.get_patient(pid)
        assert p["known_conditions"] == "BRCA1 carrier"

        db.add_family_history(pid, "Mother", "Breast cancer", "Affected", 52, carrier_status="Carrier", known_genotype="Heterozygous")
        fh = db.get_family_history(pid)
        assert fh[0]["carrier_status"] == "Carrier"
        assert fh[0]["known_genotype"] == "Heterozygous"

        hid = db.log_analysis_history(pid, "rs80357906", "Pathogenic", "1 affected", "AD 50%", "Educational only")
        assert hid > 0
        assert len(db.list_analysis_history(pid)) == 1
