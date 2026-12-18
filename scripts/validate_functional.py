"""Compare the frozen GeneRisk AI classifier with external LMNA assay outcomes."""
import argparse
from collections import defaultdict
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import re

import requests
from scipy.stats import spearmanr

from scripts.prepare_dataset import FIELDS, QUERY_URL
from src.api_client import dbnsfp_scores, extract_population_frequency, first_numeric
from src.ml_classifier import VariantMLClassifier

ACCESSION = "urn:mavedb:00001333-a-1"
ASSAY_URL = f"https://api.mavedb.org/api/v1/score-sets/{ACCESSION}/variant-details"
SNV = re.compile(r"NC_000001\.11:g\.(\d+)([ACGT])>([ACGT])")
MISSENSE = re.compile(r"p\.([A-Z][a-z]{2})\d+([A-Z][a-z]{2})")


def assay_variants():
    with requests.get(ASSAY_URL, timeout=90, stream=True) as response:
        response.raise_for_status()
        for line in response.iter_lines():
            if not line:
                continue
            row = json.loads(line)
            score = row["scores"].get("score")
            amino_acids = MISSENSE.fullmatch(row.get("targetHgvs") or "")
            if (
                not isinstance(score, (int, float)) or not math.isfinite(score) or not amino_acids
                or amino_acids[1] == amino_acids[2] or amino_acids[2] == "Ter"
            ):
                continue
            for member in (row.get("molecularRepresentation") or {}).get("members", []):
                for expression in member.get("expressions", []):
                    if matched := SNV.fullmatch(expression.get("value", "")):
                        yield (int(matched[1]), matched[2], matched[3]), row["urn"], float(score)


def annotated_lmna_snvs():
    offset = 0
    while True:
        response = requests.get(QUERY_URL, params={
            "q": "cadd.gene.genename:LMNA",
            "fields": FIELDS + ",chrom,dbnsfp.hg38,clinvar.hg38,clinvar.chrom,clinvar.ref,clinvar.alt",
            "size": 1000, "from": offset,
        }, timeout=45)
        response.raise_for_status()
        body = response.json()
        for hit in body["hits"]:
            record = hit.get("clinvar") or {}
            dbnsfp_mapping = (hit.get("dbnsfp") or {}).get("hg38")
            clinvar_mapping = record.get("hg38")
            if dbnsfp_mapping and clinvar_mapping and dbnsfp_mapping != clinvar_mapping:
                continue
            mapped = dbnsfp_mapping or clinvar_mapping
            if not isinstance(mapped, dict) or str(hit.get("chrom") or record.get("chrom")) != "1":
                continue
            start = mapped.get("start")
            ref = record.get("ref") or (hit.get("vcf") or {}).get("ref")
            alt = record.get("alt") or (hit.get("vcf") or {}).get("alt")
            if isinstance(start, int) and mapped.get("end") == start and ref in ("A", "C", "G", "T") and alt in ("A", "C", "G", "T") and ref != alt:
                cadd = hit.get("cadd") or {}
                consequence = cadd.get("consequence") or "unknown"
                if isinstance(consequence, list):
                    consequence = consequence[0] if consequence else "unknown"
                yield (start, ref, alt), {
                    "cadd_phred": first_numeric(cadd.get("phred")),
                    **dbnsfp_scores(hit),
                    "allele_frequency": extract_population_frequency(hit),
                    "consequence": str(consequence).lower(),
                }
        offset += len(body["hits"])
        if not body["hits"] or offset >= body["total"]:
            return


def validate_functional_assay(output="models/functional_validation.json"):
    classifier = VariantMLClassifier()
    if any("LMNA" in genes for genes in classifier.metrics["split_genes"].values()):
        raise ValueError("LMNA overlaps a classifier development or benchmark partition.")
    features_by_allele = dict(annotated_lmna_snvs())
    observations = defaultdict(dict)
    scores = {}
    for allele, assay_id, score in assay_variants():
        if allele not in features_by_allele or allele in observations[assay_id]:
            continue
        prediction = classifier.predict_variant(features_by_allele[allele])
        if prediction["status"] == "ok":
            observations[assay_id][allele] = prediction["pathogenic_probability"]
            scores[assay_id] = score
    matched = len(scores)
    if matched < 10:
        raise ValueError(f"Insufficient matched scored substitutions: {matched}.")
    effect = [-scores[assay_id] for assay_id in scores]
    predicted = [sum(observations[key].values()) / len(observations[key]) for key in scores]
    result = spearmanr(effect, predicted)
    if not math.isfinite(result.statistic):
        raise ValueError("Functional assay correlation is undefined.")
    with Path(classifier.model_path).open("rb") as model_file:
        digest = hashlib.file_digest(model_file, "sha256").hexdigest()
    report = {
        "model_version": classifier.metadata["model_version"],
        "model_sha256": digest,
        "evaluated_at_utc": datetime.now(timezone.utc).isoformat(),
        "assay": ACCESSION,
        "gene": "LMNA",
        "endpoint": "Loss of LMNA protein abundance, measured in ventricular cardiomyocytes",
        "matched_protein_substitutions": matched,
        "matched_snv_pairs": sum(len(group) for group in observations.values()),
        "spearman_rho": float(result.statistic),
        "note": (
            "Exploratory functional concordance on the subset with mapped single-nucleotide and usable model annotations. "
            "Multiple matched single-nucleotide alleles for a substitution are averaged. "
            "Protein abundance is one mechanism and does not supply clinical disease labels."
        ),
    }
    Path(output).write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2))
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", default="models/functional_validation.json")
    validate_functional_assay(parser.parse_args().output)
