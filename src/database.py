"""
SQLite database module for GeneRisk AI (educational prototype).

Manages synthetic demonstration patient records, family medical history,
variant analysis logs, and generated report metadata in data/generisk.db.
"""

import json
import os
import sqlite3
from uuid import uuid4
from contextlib import contextmanager
from typing import Any, Dict, List, Optional

DEFAULT_DB_PATH = os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "data",
    "generisk.db",
)


class GeneRiskDatabase:
    """SQLite persistence layer with parameterized queries and foreign keys."""

    def __init__(self, db_path: Optional[str] = None):
        self.db_path = db_path or os.environ.get("GENERISK_DB_PATH") or DEFAULT_DB_PATH
        self._memory_uri = None
        self._anchor = None
        if self.db_path == ":memory:":
            self._memory_uri = f"file:generisk-{uuid4().hex}?mode=memory&cache=shared"
            self._anchor = sqlite3.connect(self._memory_uri, uri=True, check_same_thread=False)
        else:
            db_dir = os.path.dirname(os.path.abspath(self.db_path))
            os.makedirs(db_dir, exist_ok=True)
        self.init_db()

    @contextmanager
    def _connect(self):
        conn = sqlite3.connect(self._memory_uri or self.db_path, uri=self._memory_uri is not None)
        try:
            conn.row_factory = sqlite3.Row
            conn.execute("PRAGMA foreign_keys = ON;")
            with conn:
                yield conn
        finally:
            conn.close()

    def init_db(self) -> None:
        """Create database tables if they do not exist."""
        with self._connect() as conn:
            conn.executescript(
                """
                CREATE TABLE IF NOT EXISTS patients (
                    id INTEGER PRIMARY KEY AUTOINCREMENT,
                    patient_code TEXT NOT NULL UNIQUE,
                    display_name TEXT NOT NULL,
                    age INTEGER,
                    sex TEXT,
                    ancestry_group TEXT,
                    is_synthetic INTEGER NOT NULL DEFAULT 1,
                    notes TEXT,
                    created_at TIMESTAMP DEFAULT CURRENT_TIMESTAMP,
                    updated_at TIMESTAMP DEFAULT CURRENT_TIMESTAMP
                );

                CREATE TABLE IF NOT EXISTS family_history (
                    id INTEGER PRIMARY KEY AUTOINCREMENT,
                    patient_id INTEGER NOT NULL,
                    relative_type TEXT NOT NULL,
                    condition_name TEXT NOT NULL,
                    affected_status TEXT NOT NULL DEFAULT 'Affected',
                    age_at_onset INTEGER,
                    notes TEXT,
                    created_at TIMESTAMP DEFAULT CURRENT_TIMESTAMP,
                    FOREIGN KEY (patient_id) REFERENCES patients(id) ON DELETE CASCADE
                );

                CREATE TABLE IF NOT EXISTS variant_analyses (
                    id INTEGER PRIMARY KEY AUTOINCREMENT,
                    patient_id INTEGER,
                    rsid TEXT NOT NULL,
                    gene TEXT,
                    chromosome TEXT,
                    position TEXT,
                    genome_assembly TEXT,
                    data_source TEXT NOT NULL,
                    clinical_significance TEXT,
                    cadd_phred REAL,
                    polyphen2_score REAL,
                    sift_score REAL,
                    allele_frequency REAL,
                    is_offline_demo INTEGER NOT NULL DEFAULT 0,
                    created_at TIMESTAMP DEFAULT CURRENT_TIMESTAMP,
                    FOREIGN KEY (patient_id) REFERENCES patients(id) ON DELETE SET NULL
                );

                CREATE TABLE IF NOT EXISTS family_pedigrees (
                    patient_id INTEGER PRIMARY KEY,
                    data_json TEXT NOT NULL,
                    FOREIGN KEY (patient_id) REFERENCES patients(id) ON DELETE CASCADE
                );

                CREATE TABLE IF NOT EXISTS reports (
                    id INTEGER PRIMARY KEY AUTOINCREMENT,
                    patient_id INTEGER NOT NULL,
                    report_title TEXT NOT NULL,
                    report_format TEXT NOT NULL DEFAULT 'PDF',
                    summary_text TEXT,
                    created_at TIMESTAMP DEFAULT CURRENT_TIMESTAMP,
                    FOREIGN KEY (patient_id) REFERENCES patients(id) ON DELETE CASCADE
                );

                CREATE TABLE IF NOT EXISTS ml_predictions (
                    id INTEGER PRIMARY KEY AUTOINCREMENT,
                    variant_id TEXT NOT NULL,
                    model_version TEXT NOT NULL,
                    predicted_classification TEXT NOT NULL,
                    estimated_probability REAL,
                    limitations TEXT,
                    created_at TIMESTAMP DEFAULT CURRENT_TIMESTAMP
                );

                CREATE TABLE IF NOT EXISTS analysis_history (
                    id INTEGER PRIMARY KEY AUTOINCREMENT,
                    patient_id INTEGER,
                    variant_id TEXT,
                    ml_prediction TEXT,
                    family_assessment TEXT,
                    inheritance_calculation TEXT,
                    evidence_interpretation TEXT,
                    created_at TIMESTAMP DEFAULT CURRENT_TIMESTAMP,
                    FOREIGN KEY (patient_id) REFERENCES patients(id) ON DELETE SET NULL
                );
                """
            )
            self._run_migrations(conn)

    def _run_migrations(self, conn: sqlite3.Connection) -> None:
        """Safely add Phase 3 columns to existing tables if missing."""
        patient_cols = {row["name"] for row in conn.execute("PRAGMA table_info(patients)").fetchall()}
        for col, col_type in (
            ("medical_history", "TEXT"),
            ("known_conditions", "TEXT"),
            ("previous_genetic_tests", "TEXT"),
        ):
            if col not in patient_cols:
                conn.execute(f"ALTER TABLE patients ADD COLUMN {col} {col_type}")

        fh_cols = {row["name"] for row in conn.execute("PRAGMA table_info(family_history)").fetchall()}
        for col, col_type in (
            ("carrier_status", "TEXT DEFAULT 'Unknown'"),
            ("known_genotype", "TEXT"),
        ):
            if col not in fh_cols:
                conn.execute(f"ALTER TABLE family_history ADD COLUMN {col} {col_type}")

    # --- Patients CRUD ---
    def create_patient(
        self,
        patient_code: Optional[str],
        display_name: str,
        age: Optional[int] = None,
        sex: Optional[str] = None,
        ancestry_group: Optional[str] = None,
        notes: Optional[str] = None,
        medical_history: Optional[str] = None,
        known_conditions: Optional[str] = None,
        previous_genetic_tests: Optional[str] = None,
    ) -> int:
        with self._connect() as conn:
            if patient_code is None:
                conn.execute("BEGIN IMMEDIATE")
                codes = conn.execute("SELECT patient_code FROM patients").fetchall()
                highest = max(
                    (
                        int(code[5:]) for (code,) in codes
                        if code.startswith("DEMO-") and code[5:].isascii() and code[5:].isdigit()
                    ),
                    default=0,
                )
                patient_code = f"DEMO-{highest + 1:03d}"
            cur = conn.execute(
                """
                INSERT INTO patients (
                    patient_code, display_name, age, sex, ancestry_group,
                    is_synthetic, notes, medical_history, known_conditions, previous_genetic_tests
                )
                VALUES (?, ?, ?, ?, ?, 1, ?, ?, ?, ?)
                """,
                (
                    patient_code,
                    display_name,
                    age,
                    sex,
                    ancestry_group,
                    notes,
                    medical_history,
                    known_conditions,
                    previous_genetic_tests,
                ),
            )
            return int(cur.lastrowid)

    def get_patient(self, patient_id: int) -> Optional[Dict[str, Any]]:
        with self._connect() as conn:
            row = conn.execute("SELECT * FROM patients WHERE id = ?", (patient_id,)).fetchone()
            return dict(row) if row else None

    def list_patients(self) -> List[Dict[str, Any]]:
        with self._connect() as conn:
            rows = conn.execute("SELECT * FROM patients ORDER BY id ASC").fetchall()
            return [dict(r) for r in rows]

    def update_patient(self, patient_id: int, **fields: Any) -> bool:
        allowed = {
            "display_name",
            "age",
            "sex",
            "ancestry_group",
            "notes",
            "medical_history",
            "known_conditions",
            "previous_genetic_tests",
        }
        updates = {k: v for k, v in fields.items() if k in allowed}
        if not updates:
            return False
        set_clause = ", ".join(f"{k} = ?" for k in updates)
        values = list(updates.values()) + [patient_id]
        with self._connect() as conn:
            cur = conn.execute(
                f"UPDATE patients SET {set_clause}, updated_at = CURRENT_TIMESTAMP WHERE id = ?",
                values,
            )
            return cur.rowcount > 0

    def delete_patient(self, patient_id: int) -> bool:
        with self._connect() as conn:
            cur = conn.execute("DELETE FROM patients WHERE id = ?", (patient_id,))
            return cur.rowcount > 0

    # --- Family History CRUD ---
    def add_family_history(
        self,
        patient_id: int,
        relative_type: str,
        condition_name: str,
        affected_status: str = "Affected",
        age_at_onset: Optional[int] = None,
        notes: Optional[str] = None,
        carrier_status: str = "Unknown",
        known_genotype: Optional[str] = None,
    ) -> int:
        with self._connect() as conn:
            cur = conn.execute(
                """
                INSERT INTO family_history (
                    patient_id, relative_type, condition_name, affected_status,
                    age_at_onset, notes, carrier_status, known_genotype
                )
                VALUES (?, ?, ?, ?, ?, ?, ?, ?)
                """,
                (
                    patient_id,
                    relative_type,
                    condition_name,
                    affected_status,
                    age_at_onset,
                    notes,
                    carrier_status,
                    known_genotype,
                ),
            )
            return int(cur.lastrowid)

    def get_family_history(self, patient_id: int) -> List[Dict[str, Any]]:
        with self._connect() as conn:
            rows = conn.execute(
                "SELECT * FROM family_history WHERE patient_id = ? ORDER BY id ASC",
                (patient_id,),
            ).fetchall()
            return [dict(r) for r in rows]

    def get_pedigree(self, patient_id: int) -> Optional[dict]:
        with self._connect() as conn:
            row = conn.execute("SELECT data_json FROM family_pedigrees WHERE patient_id = ?", (patient_id,)).fetchone()
            return json.loads(row["data_json"]) if row else None

    def save_pedigree(self, patient_id: int, pedigree: dict) -> None:
        with self._connect() as conn:
            conn.execute(
                """
                INSERT INTO family_pedigrees (patient_id, data_json) VALUES (?, ?)
                ON CONFLICT(patient_id) DO UPDATE SET data_json = excluded.data_json
                """,
                (patient_id, json.dumps(pedigree)),
            )

    def delete_family_history(self, record_id: int) -> bool:
        with self._connect() as conn:
            cur = conn.execute("DELETE FROM family_history WHERE id = ?", (record_id,))
            return cur.rowcount > 0

    # --- Variant Analyses CRUD ---
    def log_variant_analysis(
        self,
        rsid: str,
        data_source: str,
        patient_id: Optional[int] = None,
        gene: Optional[str] = None,
        chromosome: Optional[str] = None,
        position: Optional[str] = None,
        genome_assembly: Optional[str] = None,
        clinical_significance: Optional[str] = None,
        cadd_phred: Optional[float] = None,
        polyphen2_score: Optional[float] = None,
        sift_score: Optional[float] = None,
        allele_frequency: Optional[float] = None,
        is_offline_demo: bool = False,
    ) -> int:
        with self._connect() as conn:
            cur = conn.execute(
                """
                INSERT INTO variant_analyses (
                    patient_id, rsid, gene, chromosome, position, genome_assembly,
                    data_source, clinical_significance, cadd_phred, polyphen2_score,
                    sift_score, allele_frequency, is_offline_demo
                ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
                """,
                (
                    patient_id,
                    rsid,
                    gene,
                    chromosome,
                    str(position) if position is not None else None,
                    genome_assembly,
                    data_source,
                    clinical_significance,
                    cadd_phred,
                    polyphen2_score,
                    sift_score,
                    allele_frequency,
                    1 if is_offline_demo else 0,
                ),
            )
            return int(cur.lastrowid)

    def list_variant_analyses(self, patient_id: Optional[int] = None) -> List[Dict[str, Any]]:
        with self._connect() as conn:
            if patient_id is not None:
                rows = conn.execute(
                    "SELECT * FROM variant_analyses WHERE patient_id = ? ORDER BY created_at DESC, id DESC",
                    (patient_id,),
                ).fetchall()
            else:
                rows = conn.execute(
                    "SELECT * FROM variant_analyses ORDER BY created_at DESC, id DESC"
                ).fetchall()
            return [dict(r) for r in rows]

    # --- Reports CRUD ---
    def create_report(
        self,
        patient_id: int,
        report_title: str,
        report_format: str = "PDF",
        summary_text: Optional[str] = None,
    ) -> int:
        with self._connect() as conn:
            cur = conn.execute(
                """
                INSERT INTO reports (patient_id, report_title, report_format, summary_text)
                VALUES (?, ?, ?, ?)
                """,
                (patient_id, report_title, report_format, summary_text),
            )
            return int(cur.lastrowid)

    def list_reports(self, patient_id: Optional[int] = None) -> List[Dict[str, Any]]:
        with self._connect() as conn:
            if patient_id is not None:
                rows = conn.execute(
                    "SELECT * FROM reports WHERE patient_id = ? ORDER BY created_at DESC, id DESC",
                    (patient_id,),
                ).fetchall()
            else:
                rows = conn.execute("SELECT * FROM reports ORDER BY created_at DESC, id DESC").fetchall()
            return [dict(r) for r in rows]

    # --- ML Predictions CRUD (Phase 2) ---
    def log_ml_prediction(
        self,
        variant_id: str,
        model_version: str,
        predicted_classification: str,
        estimated_probability: Optional[float],
        limitations: str,
    ) -> int:
        with self._connect() as conn:
            cur = conn.execute(
                """
                INSERT INTO ml_predictions (
                    variant_id, model_version, predicted_classification,
                    estimated_probability, limitations
                ) VALUES (?, ?, ?, ?, ?)
                """,
                (variant_id, model_version, predicted_classification, estimated_probability, limitations),
            )
            return int(cur.lastrowid)

    def list_ml_predictions(self, variant_id: Optional[str] = None) -> List[Dict[str, Any]]:
        with self._connect() as conn:
            if variant_id is not None:
                rows = conn.execute(
                    "SELECT * FROM ml_predictions WHERE variant_id = ? ORDER BY created_at DESC, id DESC",
                    (variant_id,),
                ).fetchall()
            else:
                rows = conn.execute(
                    "SELECT * FROM ml_predictions ORDER BY created_at DESC, id DESC"
                ).fetchall()
            return [dict(r) for r in rows]

    # --- Analysis History CRUD (Phase 3) ---
    def log_analysis_history(
        self,
        patient_id: Optional[int],
        variant_id: Optional[str],
        ml_prediction: Optional[str],
        family_assessment: Optional[str],
        inheritance_calculation: Optional[str],
        evidence_interpretation: Optional[str],
    ) -> int:
        with self._connect() as conn:
            cur = conn.execute(
                """
                INSERT INTO analysis_history (
                    patient_id, variant_id, ml_prediction, family_assessment,
                    inheritance_calculation, evidence_interpretation
                ) VALUES (?, ?, ?, ?, ?, ?)
                """,
                (
                    patient_id,
                    variant_id,
                    ml_prediction,
                    family_assessment,
                    inheritance_calculation,
                    evidence_interpretation,
                ),
            )
            return int(cur.lastrowid)

    def list_analysis_history(self, patient_id: Optional[int] = None) -> List[Dict[str, Any]]:
        with self._connect() as conn:
            if patient_id is not None:
                rows = conn.execute(
                    "SELECT * FROM analysis_history WHERE patient_id = ? ORDER BY created_at DESC, id DESC",
                    (patient_id,),
                ).fetchall()
            else:
                rows = conn.execute(
                    "SELECT * FROM analysis_history ORDER BY created_at DESC, id DESC"
                ).fetchall()
            return [dict(r) for r in rows]
