"""Phase 1 unit tests: database CRUD, offline demo data, and visualization edge cases."""

import os
import tempfile
from pathlib import Path
from src.database import GeneRiskDatabase
from src.offline_data import (
    get_offline_variant,
    list_offline_variants,
    seed_synthetic_patients,
)
from src.visualizations import (
    create_allele_frequency_chart,
    create_pathogenicity_chart,
    create_variant_impact_chart,
    interpret_cadd,
)


def test_database_crud_and_foreign_keys():
    with tempfile.TemporaryDirectory(dir=".", ignore_cleanup_errors=True) as tmp_dir:
        db_file = Path(tmp_dir) / "test_generisk.db"
        db = GeneRiskDatabase(str(db_file))
        assert os.path.exists(db_file)

        pid = db.create_patient("DEMO-TEST", "Synthetic Test", age=30, sex="Female")
        patient = db.get_patient(pid)
        assert patient is not None
        assert patient["patient_code"] == "DEMO-TEST"
        assert patient["is_synthetic"] == 1

        assert db.update_patient(pid, age=31) is True
        assert db.get_patient(pid)["age"] == 31

        fid = db.add_family_history(pid, "Mother", "Breast cancer", "Affected", 50)
        assert len(db.get_family_history(pid)) == 1

        vid = db.log_variant_analysis(
            rsid="rs80357906",
            data_source="Offline Demo",
            patient_id=pid,
            gene="BRCA1",
            genome_assembly="GRCh38",
            is_offline_demo=True,
        )
        assert vid > 0
        assert len(db.list_variant_analyses(pid)) == 1

        rid = db.create_report(pid, "Demo Report", "PDF", "Educational summary")
        assert rid > 0
        assert len(db.list_reports(pid)) == 1

        # Cascade delete patient removes family_history and reports
        assert db.delete_patient(pid) is True
        assert db.get_family_history(pid) == []
        assert db.list_reports(pid) == []


def test_offline_data_retrieval_and_seeding():
    for key in ("rs334", "HBB", "BRCA1", "BRCA2", "CFTR", "APOE"):
        rec = get_offline_variant(key)
        assert rec is not None
        assert rec["success"] is True
        assert rec["is_offline_demo"] is True
        assert rec["genome_assembly"] == "GRCh38"

    assert len(list_offline_variants()) >= 5
    assert get_offline_variant("NONEXISTENT_GENE_XYZ") is None

    with tempfile.TemporaryDirectory(dir=".", ignore_cleanup_errors=True) as tmp_dir:
        db = GeneRiskDatabase(str(Path(tmp_dir) / "seed.db"))
        seed_synthetic_patients(db)
        patients = db.list_patients()
        assert len(patients) >= 2


def test_patient_code_allocation_with_deleted_record(tmp_path):
    db = GeneRiskDatabase(str(tmp_path / "patients.db"))
    first = db.create_patient("DEMO-001", "First")
    db.create_patient("DEMO-002", "Second")
    db.delete_patient(first)
    created = db.create_patient(None, "New")
    assert db.get_patient(created)["patient_code"] == "DEMO-003"


def test_zero_and_missing_value_handling():
    # Zero values must NOT be skipped as falsy
    fv_zeros = {
        "cadd_phred": 0.0,
        "polyphen2_hdiv_score": 0.0,
        "sift_score": 0.0,
        "bravo_af": 0.0,
    }
    fig_path = create_pathogenicity_chart(fv_zeros)
    assert fig_path is not None
    assert len(fig_path.data) == 3

    fig_af = create_allele_frequency_chart(fv_zeros)
    assert fig_af is not None

    fig_imp = create_variant_impact_chart(fv_zeros)
    assert fig_imp is not None

    # CADD < 20 must not be labeled Benign
    label, _ = interpret_cadd(10.0)
    assert "Benign" not in label

    # All-None values return None cleanly without raising
    fv_none = {
        "cadd_phred": None,
        "polyphen2_hdiv_score": None,
        "sift_score": None,
        "bravo_af": None,
    }
    assert create_pathogenicity_chart(fv_none) is None
    assert create_allele_frequency_chart(fv_none) is None
    assert create_variant_impact_chart(fv_none) is None
