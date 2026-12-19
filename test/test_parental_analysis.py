"""Tests for src/parental_analysis.py and data/gene_inheritance.json."""

from src.parental_analysis import analyze_parental_variants, load_gene_inheritance


def test_gene_inheritance_json_loads():
    data = load_gene_inheritance()
    for gene in ("CFTR", "HBB", "BRCA1", "HTT", "DMD", "F8", "LMNA"):
        assert gene in data
        assert data[gene]["mode"] in ("AD", "AR", "XLR", "XLD")


def test_autosomal_recessive_matching_variants():
    p1 = [{"chrom": "11", "pos": 5227002, "ref": "T", "alt": "A", "gene": "HBB", "genotype": "0/1"}]
    p2 = [{"chrom": "11", "pos": 5227002, "ref": "T", "alt": "A", "gene": "HBB", "genotype": "0/1"}]
    res = analyze_parental_variants(p1, p2)
    assert len(res["variants"]) == 1
    probs = res["variants"][0]["child_probabilities"]
    assert probs["affected_conditional"] == 0.25
    assert probs["carrier_conditional"] == 0.50
    assert probs["unaffected_conditional"] == 0.25
    assert res["compound_heterozygosity"] == []


def test_x_linked_recessive_son_and_daughter_breakdown():
    p1 = [{"chrom": "X", "pos": 154837700, "ref": "G", "alt": "A", "gene": "F8", "genotype": "0/1"}]
    p2 = [{"chrom": "X", "pos": 154837700, "ref": "G", "alt": "A", "gene": "F8", "genotype": "0/0"}]
    res = analyze_parental_variants(p1, p2)
    assert len(res["variants"]) == 1
    xb = res["variants"][0]["x_linked_breakdown"]
    assert xb["son"] == {"affected": 0.5, "carrier": 0.0, "unaffected": 0.5}
    assert xb["daughter"] == {"affected": 0.0, "carrier": 0.5, "unaffected": 0.5}


def test_compound_heterozygosity_flagged_for_ar_gene():
    p1 = [{"chrom": "7", "pos": 117559590, "ref": "CTT", "alt": "C", "gene": "CFTR", "genotype": "0/1"}]
    p2 = [{"chrom": "7", "pos": 117587806, "ref": "G", "alt": "A", "gene": "CFTR", "genotype": "0/1"}]
    res = analyze_parental_variants(p1, p2)
    assert len(res["compound_heterozygosity"]) == 1
    alert = res["compound_heterozygosity"][0]
    assert alert["gene"] == "CFTR"
    assert alert["affected_risk"] == 0.25


def test_bundled_example_vcf_pairs_expected_probabilities():
    import os
    from src.pages_parent_child import BUNDLED_COUPLE_EXAMPLES, _EXAMPLES_DIR, _alleles_to_records
    from src.variant_workspace import parse_synthetic_vcf

    expected = {
        "HBB rs334 (Carrier x Carrier, AR)": (0.25, 0.50, 0.25),
        "BRCA1 rs80357906 (One Affected Parent, AD)": (0.50, 0.0, 0.50),
        "F8 (Carrier Mother, XLR)": (0.25, 0.25, 0.50),
    }
    for name, (fa, fb) in BUNDLED_COUPLE_EXAMPLES.items():
        with open(os.path.join(_EXAMPLES_DIR, fa), "rb") as f1, open(os.path.join(_EXAMPLES_DIR, fb), "rb") as f2:
            a1, i1 = parse_synthetic_vcf(f1.read(), "GRCh38")
            a2, i2 = parse_synthetic_vcf(f2.read(), "GRCh38")
        assert not i1 and not i2
        res = analyze_parental_variants(_alleles_to_records(a1), _alleles_to_records(a2))
        if name in expected:
            probs = res["variants"][0]["child_probabilities"]
            assert (probs["affected_conditional"], probs["carrier_conditional"], probs["unaffected_conditional"]) == expected[name]
        else:
            assert res["compound_heterozygosity"][0]["affected_risk"] == 0.25


def test_pdf_report_includes_child_risk_section():
    from src.pdf_report import generate_pdf_report

    p1 = [{"chrom": "11", "pos": 5227002, "ref": "T", "alt": "A", "gene": "HBB", "genotype": "0/1"}]
    p2 = [{"chrom": "11", "pos": 5227002, "ref": "T", "alt": "A", "gene": "HBB", "genotype": "0/1"}]
    pc_res = analyze_parental_variants(p1, p2)
    pdf_bytes = generate_pdf_report(parent_child_result=pc_res, report_id="GR-CHILD-1")
    assert pdf_bytes.startswith(b"%PDF-")
    assert len(pdf_bytes) > 1000
