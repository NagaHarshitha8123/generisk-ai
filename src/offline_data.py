"""
Offline demonstration data for GeneRisk AI (educational prototype).

Contains verifiable reference variant identifiers for HBB, BRCA1, BRCA2, CFTR,
and APOE structured to match GeneticDataAPIClient.get_combined_data() output.
Missing scores are explicitly set to None rather than fabricated.
"""

from typing import Dict, List, Optional


OFFLINE_VARIANTS: Dict[str, Dict] = {
    "rs334": {
        "variant_id": "rs334",
        "gene_symbol": "HBB",
        "genome_assembly": "GRCh38",
        "is_offline_demo": True,
        "success": True,
        "favor": {
            "variant_id": "rs334",
            "source": "Offline Demo (Reference)",
            "variant_vcf": "11-5227002-T-A",
            "chromosome": "11",
            "position": 5227002,
            "rsid": "rs334",
            "gene": "HBB",
            "category": "exonic",
            "exonic_category": "nonsynonymous SNV",
            "exonic_info": "HBB:NM_000518:exon1:c.20A>T:p.E7V",
            "bravo_af": None,
            "bravo_an": None,
            "bravo_ac": None,
            "polyphen2_hdiv_score": None,
            "polyphen2_hvar_score": None,
            "sift_score": None,
            "cadd_phred": None,
            "mutation_taster_score": None,
            "mutation_assessor_score": None,
            "metasvm_pred": None,
            "filter_status": "PASS",
            "raw_data": {"note": "Offline reference record; live scores require API mode."},
        },
        "myvariant": {
            "variant_id": "rs334",
            "source": "Offline Demo (ClinVar Reference)",
            "gene": "HBB",
            "consequence": "missense_variant",
            "cadd_score": None,
            "clinical_significance": "Pathogenic",
            "diseases": ["Sickle cell anemia"],
        },
        "ensembl": {
            "variant_id": "rs334",
            "source": "Offline Demo (Ensembl Reference)",
            "name": "rs334",
            "var_class": "SNP",
            "most_severe_consequence": "missense_variant",
            "clinical_significance": ["pathogenic"],
            "evidence": ["Cited"],
            "synonyms": [],
            "MAF": None,
            "minor_allele": "A",
            "mappings": [
                {
                    "chromosome": "11",
                    "start": 5227002,
                    "end": 5227002,
                    "strand": 1,
                    "allele_string": "T/A",
                    "assembly": "GRCh38",
                    "location": "11:5227002-5227002",
                }
            ],
            "raw_data": {},
        },
    },
    "rs80357906": {
        "variant_id": "rs80357906",
        "gene_symbol": "BRCA1",
        "genome_assembly": "GRCh38",
        "is_offline_demo": True,
        "success": True,
        "favor": {
            "variant_id": "rs80357906",
            "source": "Offline Demo (Reference)",
            "variant_vcf": "17-43071077-G-A",
            "chromosome": "17",
            "position": 43071077,
            "rsid": "rs80357906",
            "gene": "BRCA1",
            "category": "exonic",
            "exonic_category": "frameshift / pathogenic reference",
            "exonic_info": "BRCA1 (5266dupC / c.5266dupC reference)",
            "bravo_af": None,
            "bravo_an": None,
            "bravo_ac": None,
            "polyphen2_hdiv_score": None,
            "polyphen2_hvar_score": None,
            "sift_score": None,
            "cadd_phred": None,
            "mutation_taster_score": None,
            "mutation_assessor_score": None,
            "metasvm_pred": None,
            "filter_status": "PASS",
            "raw_data": {"note": "Offline reference record; live scores require API mode."},
        },
        "myvariant": {
            "variant_id": "rs80357906",
            "source": "Offline Demo (ClinVar Reference)",
            "gene": "BRCA1",
            "consequence": "frameshift_variant",
            "cadd_score": None,
            "clinical_significance": "Pathogenic",
            "diseases": ["Hereditary breast and ovarian cancer syndrome"],
        },
        "ensembl": {
            "variant_id": "rs80357906",
            "source": "Offline Demo (Ensembl Reference)",
            "name": "rs80357906",
            "var_class": "insertion",
            "most_severe_consequence": "frameshift_variant",
            "clinical_significance": ["pathogenic"],
            "evidence": ["Cited"],
            "synonyms": [],
            "MAF": None,
            "minor_allele": None,
            "mappings": [
                {
                    "chromosome": "17",
                    "start": 43071077,
                    "end": 43071077,
                    "strand": -1,
                    "allele_string": "-/G",
                    "assembly": "GRCh38",
                    "location": "17:43071077-43071077",
                }
            ],
            "raw_data": {},
        },
    },
    "rs80359550": {
        "variant_id": "rs80359550",
        "gene_symbol": "BRCA2",
        "genome_assembly": "GRCh38",
        "is_offline_demo": True,
        "success": True,
        "favor": {
            "variant_id": "rs80359550",
            "source": "Offline Demo (Reference)",
            "variant_vcf": None,
            "chromosome": "13",
            "position": 32340300,
            "rsid": "rs80359550",
            "gene": "BRCA2",
            "category": "exonic",
            "exonic_category": "frameshift_variant",
            "exonic_info": "BRCA2 (c.5946delT reference)",
            "bravo_af": None,
            "bravo_an": None,
            "bravo_ac": None,
            "polyphen2_hdiv_score": None,
            "polyphen2_hvar_score": None,
            "sift_score": None,
            "cadd_phred": None,
            "mutation_taster_score": None,
            "mutation_assessor_score": None,
            "metasvm_pred": None,
            "filter_status": "PASS",
            "raw_data": {"note": "Offline reference record; live scores require API mode."},
        },
        "myvariant": {
            "variant_id": "rs80359550",
            "source": "Offline Demo (ClinVar Reference)",
            "gene": "BRCA2",
            "consequence": "frameshift_variant",
            "cadd_score": None,
            "clinical_significance": "Pathogenic",
            "diseases": ["Hereditary breast and ovarian cancer syndrome"],
        },
        "ensembl": {
            "variant_id": "rs80359550",
            "source": "Offline Demo (Ensembl Reference)",
            "name": "rs80359550",
            "var_class": "deletion",
            "most_severe_consequence": "frameshift_variant",
            "clinical_significance": ["pathogenic"],
            "evidence": ["Cited"],
            "synonyms": [],
            "MAF": None,
            "minor_allele": None,
            "mappings": [
                {
                    "chromosome": "13",
                    "start": 32340300,
                    "end": 32340300,
                    "strand": 1,
                    "allele_string": "T/-",
                    "assembly": "GRCh38",
                    "location": "13:32340300-32340300",
                }
            ],
            "raw_data": {},
        },
    },
    "rs113993960": {
        "variant_id": "rs113993960",
        "gene_symbol": "CFTR",
        "genome_assembly": "GRCh38",
        "is_offline_demo": True,
        "success": True,
        "favor": {
            "variant_id": "rs113993960",
            "source": "Offline Demo (Reference)",
            "variant_vcf": None,
            "chromosome": "7",
            "position": 117559590,
            "rsid": "rs113993960",
            "gene": "CFTR",
            "category": "exonic",
            "exonic_category": "inframe_deletion",
            "exonic_info": "CFTR (F508del / p.Phe508del reference)",
            "bravo_af": None,
            "bravo_an": None,
            "bravo_ac": None,
            "polyphen2_hdiv_score": None,
            "polyphen2_hvar_score": None,
            "sift_score": None,
            "cadd_phred": None,
            "mutation_taster_score": None,
            "mutation_assessor_score": None,
            "metasvm_pred": None,
            "filter_status": "PASS",
            "raw_data": {"note": "Offline reference record; live scores require API mode."},
        },
        "myvariant": {
            "variant_id": "rs113993960",
            "source": "Offline Demo (ClinVar Reference)",
            "gene": "CFTR",
            "consequence": "inframe_deletion",
            "cadd_score": None,
            "clinical_significance": "Pathogenic",
            "diseases": ["Cystic fibrosis"],
        },
        "ensembl": {
            "variant_id": "rs113993960",
            "source": "Offline Demo (Ensembl Reference)",
            "name": "rs113993960",
            "var_class": "deletion",
            "most_severe_consequence": "inframe_deletion",
            "clinical_significance": ["pathogenic"],
            "evidence": ["Cited"],
            "synonyms": [],
            "MAF": None,
            "minor_allele": None,
            "mappings": [
                {
                    "chromosome": "7",
                    "start": 117559590,
                    "end": 117559593,
                    "strand": 1,
                    "allele_string": "CTT/-",
                    "assembly": "GRCh38",
                    "location": "7:117559590-117559593",
                }
            ],
            "raw_data": {},
        },
    },
    "rs429358": {
        "variant_id": "rs429358",
        "gene_symbol": "APOE",
        "genome_assembly": "GRCh38",
        "is_offline_demo": True,
        "success": True,
        "favor": {
            "variant_id": "rs429358",
            "source": "Offline Demo (Reference)",
            "variant_vcf": "19-44908684-T-C",
            "chromosome": "19",
            "position": 44908684,
            "rsid": "rs429358",
            "gene": "APOE",
            "category": "exonic",
            "exonic_category": "nonsynonymous SNV",
            "exonic_info": "APOE:NM_000041:exon4:c.388T>C:p.C130R (APOE e4 defining SNP)",
            "bravo_af": None,
            "bravo_an": None,
            "bravo_ac": None,
            "polyphen2_hdiv_score": None,
            "polyphen2_hvar_score": None,
            "sift_score": None,
            "cadd_phred": None,
            "mutation_taster_score": None,
            "mutation_assessor_score": None,
            "metasvm_pred": None,
            "filter_status": "PASS",
            "raw_data": {"note": "Offline reference record; live scores require API mode."},
        },
        "myvariant": {
            "variant_id": "rs429358",
            "source": "Offline Demo (ClinVar Reference)",
            "gene": "APOE",
            "consequence": "missense_variant",
            "cadd_score": None,
            "clinical_significance": "risk factor",
            "diseases": ["Alzheimer disease susceptibility"],
        },
        "ensembl": {
            "variant_id": "rs429358",
            "source": "Offline Demo (Ensembl Reference)",
            "name": "rs429358",
            "var_class": "SNP",
            "most_severe_consequence": "missense_variant",
            "clinical_significance": ["risk factor"],
            "evidence": ["Cited"],
            "synonyms": [],
            "MAF": None,
            "minor_allele": "C",
            "mappings": [
                {
                    "chromosome": "19",
                    "start": 44908684,
                    "end": 44908684,
                    "strand": 1,
                    "allele_string": "T/C",
                    "assembly": "GRCh38",
                    "location": "19:44908684-44908684",
                }
            ],
            "raw_data": {},
        },
    },
}

OFFLINE_GENE_TO_RSID: Dict[str, str] = {
    "HBB": "rs334",
    "BRCA1": "rs80357906",
    "BRCA2": "rs80359550",
    "CFTR": "rs113993960",
    "APOE": "rs429358",
}


def get_offline_variant(query: str) -> Optional[Dict]:
    """Return an offline demonstration variant record by rsID or gene symbol."""
    if not query:
        return None
    cleaned = query.strip()
    if cleaned.lower() in OFFLINE_VARIANTS:
        return OFFLINE_VARIANTS[cleaned.lower()]
    upper = cleaned.upper()
    if upper in OFFLINE_GENE_TO_RSID:
        return OFFLINE_VARIANTS[OFFLINE_GENE_TO_RSID[upper]]
    return None


def list_offline_variants() -> List[Dict[str, str]]:
    """Return summary metadata for all available offline demonstration variants."""
    return [
        {
            "rsid": v["variant_id"],
            "gene": v["gene_symbol"],
            "assembly": v["genome_assembly"],
            "clinical_significance": v["myvariant"]["clinical_significance"],
        }
        for v in OFFLINE_VARIANTS.values()
    ]


def seed_synthetic_patients(db) -> None:
    """Seed synthetic demonstration patients into SQLite if none exist."""
    if db.list_patients():
        return

    p1 = db.create_patient(
        patient_code="DEMO-001",
        display_name="Synthetic Patient A (Demo)",
        age=34,
        sex="Female",
        ancestry_group="European (Synthetic)",
        notes="Synthetic educational record for BRCA1/APOE demonstration.",
    )
    db.add_family_history(p1, "Mother", "Breast cancer", "Affected", 48, "Synthetic record")
    db.add_family_history(p1, "Maternal Aunt", "Ovarian cancer", "Affected", 54, "Synthetic record")

    p2 = db.create_patient(
        patient_code="DEMO-002",
        display_name="Synthetic Patient B (Demo)",
        age=28,
        sex="Male",
        ancestry_group="African (Synthetic)",
        notes="Synthetic educational record for HBB carrier demonstration.",
    )
    db.add_family_history(p2, "Sibling", "Sickle cell trait", "Carrier", None, "Synthetic record")
