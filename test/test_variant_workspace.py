from dataclasses import replace

import pytest
import requests

from src.pedigree import normalize_pedigree, pedigree_template, summarize_pedigree
from src.variant_workspace import VariantAllele, clinical_evidence, parse_synthetic_vcf
from src.workspace_annotations import AnnotationUnavailable, annotate_workspace_input
from src.api_client import GeneticDataAPIClient
from src.pages_variant_workspace import SYNTHETIC_VCF, _annotate


def test_vcf_expands_deduplicates_and_ignores_sample_fields():
    vcf = (
        "##fileformat=VCFv4.3\n##reference=hg38\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSYNTHETIC\n"
        "chr19\t44908684\trs429358\tT\tC,G,<DEL>\t.\tPASS\t.\tGT\t1/2\n"
        "19\t44908684\t.\tT\tC\t.\tPASS\t.\tGT\t0/1\n"
        "19\t0\t.\tT\tC\t.\tPASS\t.\tGT\t0/1\n"
    ).encode()
    alleles, issues = parse_synthetic_vcf(vcf, "GRCh38")
    assert [allele.alt for allele in alleles] == ["C", "G"]
    assert [line for line, _ in issues] == [4, 6]
    assert alleles[0].genotype == "unknown"
    with pytest.raises(ValueError, match="different genome assembly"):
        parse_synthetic_vcf(vcf, "GRCh37")


def test_vcf_parses_first_sample_gt_and_handles_missing_or_invalid():
    vcf = (
        "##fileformat=VCFv4.3\n##reference=hg38\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE1\tSAMPLE2\n"
        "1\t100\t.\tA\tG\t.\tPASS\t.\tGT:DP\t0/0:20\t1/1:30\n"
        "1\t101\t.\tA\tG\t.\tPASS\t.\tDP:GT\t20:0/1\t0/0:30\n"
        "1\t102\t.\tA\tG\t.\tPASS\t.\tGT\t1/1\t0/0\n"
        "1\t103\t.\tA\tG\t.\tPASS\t.\tGT\t0|1\t0/0\n"
        "1\t104\t.\tA\tG\t.\tPASS\t.\tGT\t./.\t0/0\n"
        "1\t105\t.\tA\tG\t.\tPASS\t.\tDP\t20\t30\n"
    ).encode()
    alleles, issues = parse_synthetic_vcf(vcf, "GRCh38")
    assert not issues
    assert [a.genotype for a in alleles] == ["0/0", "0/1", "1/1", "0|1", "unknown", "unknown"]


def test_offline_requires_exact_reference_and_allele(monkeypatch):
    def no_network(*args, **kwargs):
        raise AssertionError("Offline annotation attempted a public request")

    monkeypatch.setattr(requests, "get", no_network)
    alleles, issues = parse_synthetic_vcf(SYNTHETIC_VCF.encode(), "GRCh38")
    assert not issues
    assert [annotate_workspace_input(allele, False)["variant_id"] for allele in alleles] == ["rs334", "rs429358"]
    for changed in (replace(alleles[0], ref="C"), replace(alleles[0], alt="G"), replace(alleles[0], assembly="GRCh37")):
        assert annotate_workspace_input(changed, False) is None


def test_live_rejects_mismatched_rsid_and_does_not_cache_outages(monkeypatch):
    query = VariantAllele("GRCh38", "19", 44908684, "T", "C", "rs429358")
    wrong_allele = {"allele_locus": {"chromosome": "19", "GRCh38": 44908684, "ref": "T", "alt": "G"}}
    monkeypatch.setattr(GeneticDataAPIClient, "get_myvariant_data", lambda *args: wrong_allele)
    calls = []

    class Response:
        status_code = 200

        def json(self):
            return {"hits": [], "total": 0}

    def request(url, **kwargs):
        calls.append(url)
        if "ensembl" in url:
            raise requests.Timeout()
        return Response()

    monkeypatch.setattr(requests, "get", request)
    _annotate.cache_clear()
    for _ in range(2):
        with pytest.raises(AnnotationUnavailable):
            _annotate(query, True, 1)
    assert len(calls) == 4
    _annotate.cache_clear()


def test_evidence_conflicts_remain_distinct():
    assert clinical_evidence("Risk factor")["classification"] == "Other or mixed assertions"
    assert clinical_evidence(["Likely benign", "Pathogenic"])["classification"] == "Conflicting assertions"
    assert clinical_evidence(["Pathogenic", "Uncertain significance"])["classification"] == "Uncertain or mixed assertions"
    assert clinical_evidence(None)["classification"] == "Insufficient reported evidence"


def test_pedigree_links_reject_invalid_generations_and_persist(tmp_path):
    from src.database import GeneRiskDatabase

    family = pedigree_template()
    family[-3]["Genotype"] = "0/0"
    family[-2]["Genotype"] = "0/0"
    family[-1]["Genotype"] = "1/1"
    family = normalize_pedigree(family)
    counts, checks = summarize_pedigree(family)
    assert counts["Unknown"] == 7
    assert checks == [{"Child": "I1", "Parent 1": "P1", "Parent 2": "P2", "Genotype check": "Incompatible"}]
    db = GeneRiskDatabase(str(tmp_path / "pedigrees.db"))
    patient = db.create_patient(None, "Synthetic patient")
    other = db.create_patient(None, "Second synthetic patient")
    saved = {"family": family, "condition": "Demo", "variant": "Synthetic allele"}
    db.save_pedigree(patient, saved)
    assert db.get_pedigree(patient) == saved
    assert db.get_pedigree(other) is None
    db.delete_patient(patient)
    assert db.get_pedigree(patient) is None
    family[-1]["Parent 1"] = "G1"
    with pytest.raises(ValueError, match="preceding generation"):
        normalize_pedigree(family)
