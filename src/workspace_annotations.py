"""Annotation lookups for validated synthetic inputs."""
import re

import requests

from src.api_client import GeneticDataAPIClient
from src.ml_classifier import extract_features_from_combined
from src.offline_data import OFFLINE_VARIANTS, get_offline_variant
from src.variant_workspace import RSID, VariantAllele, chromosome_name, clinical_evidence


class AnnotationUnavailable(Exception):
    """Temporary provider outage or no usable response."""


def _exact_locus(record, allele):
    locus = (record or {}).get("allele_locus") or {}
    return (
        chromosome_name(str(locus.get("chromosome"))) == allele.chromosome
        and str(locus.get(allele.assembly)) == str(allele.position)
        and locus.get("ref") == allele.ref
        and locus.get("alt") == allele.alt
    )


def _ensembl_coordinate(allele):
    host = "https://rest.ensembl.org" if allele.assembly == "GRCh38" else "https://grch37.rest.ensembl.org"
    response = requests.get(
        f"{host}/overlap/region/human/{allele.chromosome}:{allele.position}-{allele.position}",
        params={"feature": "variation"},
        headers={"Accept": "application/json", "Content-Type": "application/json"},
        timeout=(3, 6),
        allow_redirects=False,
    )
    if response.status_code != 200:
        raise requests.HTTPError("Ensembl did not return an annotation response.")
    records = response.json()
    matches = {}
    for entry in records if isinstance(records, list) else []:
        if not isinstance(entry, dict):
            continue
        rsid = entry.get("id") or ""
        if (
            entry.get("strand") == 1
            and chromosome_name(str(entry.get("seq_region_name"))) == allele.chromosome
            and entry.get("assembly_name") == allele.assembly
            and entry.get("start") == entry.get("end") == allele.position
            and entry.get("alleles") == [allele.ref, allele.alt]
            and RSID.fullmatch(rsid)
        ):
            matches[rsid] = entry
    if len(matches) != 1:
        return None
    rsid, entry = next(iter(matches.items()))
    return {
        "variant_id": rsid,
        "source": "Ensembl overlap",
        "most_severe_consequence": entry.get("consequence_type"),
    }


def _myvariant_coordinate(client, allele):
    if allele.assembly == "GRCh37":
        return client.get_myvariant_data(f"chr{allele.chromosome}:g.{allele.position}{allele.ref}>{allele.alt}")
    response = requests.get(
        f"{client.myvariant_base}/query",
        params={
            "q": f"clinvar.hg38.start:{allele.position} AND clinvar.chrom:{allele.chromosome}",
            "fields": "clinvar.hg38,clinvar.chrom,clinvar.ref,clinvar.alt,vcf",
            "size": 30,
        },
        timeout=(3, 6),
        allow_redirects=False,
    )
    if response.status_code != 200:
        raise requests.HTTPError("MyVariant.info did not return an annotation response.")
    candidates = []
    result = response.json()
    hits = result.get("hits", [])
    if result.get("total", 0) > len(hits):
        return None
    for hit in hits:
        clinvar = hit.get("clinvar") or {}
        vcf = hit.get("vcf") or {}
        if (
            (vcf.get("ref") or clinvar.get("ref")) == allele.ref
            and (vcf.get("alt") or clinvar.get("alt")) == allele.alt
            and chromosome_name(str(clinvar.get("chrom"))) == allele.chromosome
            and str((clinvar.get("hg38") or {}).get("start")) == str(allele.position)
            and re.fullmatch(r"chr(?:[0-9]{1,2}|X|Y|M|MT):g\.[0-9]{1,9}[ACGT]>[ACGT]", hit.get("_id", ""))
        ):
            candidates.append(hit["_id"])
    return client.get_myvariant_data(candidates[0]) if len(candidates) == 1 else None


def annotate_workspace_input(query, live):
    if isinstance(query, str):
        if not live:
            return get_offline_variant(query)
        client = GeneticDataAPIClient()
        client.timeout = (3, 6)
        combined = client.get_combined_data(query)
        if not combined["success"]:
            raise AnnotationUnavailable("No usable provider response for this rsID.")
        return combined

    if not live:
        if query.assembly != "GRCh38":
            return None
        expected = f"{query.chromosome}-{query.position}-{query.ref}-{query.alt}"
        return next(
            (record for record in OFFLINE_VARIANTS.values()
             if record["genome_assembly"] == query.assembly
             and (record.get("favor") or {}).get("variant_vcf") == expected),
            None,
        )

    client = GeneticDataAPIClient()
    client.timeout = (3, 6)
    myvariant = client.get_myvariant_data(query.rsid_hint) if query.rsid_hint else None
    myvariant_failed = False
    if query.is_snv and not _exact_locus(myvariant, query):
        try:
            myvariant = _myvariant_coordinate(client, query)
        except (requests.RequestException, ValueError, AttributeError, TypeError):
            myvariant = None
            myvariant_failed = True
    if _exact_locus(myvariant, query):
        return {"success": True, "variant_id": myvariant.get("rsid") or query.key, "myvariant": myvariant}
    if not query.is_snv:
        return None
    try:
        ensembl = _ensembl_coordinate(query)
    except (requests.RequestException, ValueError, AttributeError, TypeError) as exc:
        raise AnnotationUnavailable("Coordinate services did not return a usable response. Retry later.") from exc
    if ensembl is not None:
        return {"success": True, "variant_id": ensembl["variant_id"], "ensembl": ensembl}
    if myvariant_failed:
        raise AnnotationUnavailable("MyVariant.info did not return a usable response. Ensembl found no exact match.")
    return None


def workspace_summary(query, data, classifier):
    data = data or {}
    myvariant = data.get("myvariant") or {}
    ensembl = data.get("ensembl") or {}
    favor = data.get("favor") or {}
    reports = myvariant.get("clinical_reports") or []
    significance = [report.get("significance") for report in reports]
    aggregate = myvariant.get("clinical_significance")
    significance.extend(aggregate if isinstance(aggregate, list) else [aggregate])
    evidence = clinical_evidence(significance)
    reviews = sorted({str(report["review"]) for report in reports if report.get("review")})
    conditions = [
        item.get("name") if isinstance(item, dict) else item
        for item in myvariant.get("diseases") or []
    ]
    mapping = next(
        (item for item in ensembl.get("mappings", []) if item.get("assembly") == "GRCh38"),
        {},
    )
    if not mapping:
        locus = myvariant.get("allele_locus") or {}
        for build in ("GRCh38", "GRCh37"):
            position_text = str(locus.get(build))
            if position_text.isascii() and position_text.isdigit() and 1 <= len(position_text) <= 9:
                mapping = {"assembly": build, "chromosome": locus.get("chromosome"), "start": int(position_text)}
                break
    is_allele = isinstance(query, VariantAllele)
    chrom = query.chromosome if is_allele else chromosome_name(str(mapping.get("chromosome", "")))
    position = query.position if is_allele else mapping.get("start")
    assembly = query.assembly if is_allele else mapping.get("assembly")
    features = extract_features_from_combined(data)
    prediction = classifier.predict_variant(features) if data else None
    return {
        "Input": query.key if is_allele else query,
        "Resolved variant": data.get("variant_id"),
        "Assembly": assembly,
        "Chromosome": chrom,
        "Position": position,
        "REF": query.ref if is_allele else None,
        "ALT": query.alt if is_allele else None,
        "Gene": myvariant.get("gene") or favor.get("gene") or data.get("gene_symbol"),
        "Consequence": myvariant.get("consequence") or ensembl.get("most_severe_consequence"),
        "Annotation sources": ", ".join(
            provider["source"] for provider in (myvariant, ensembl, favor) if provider.get("source")
        ),
        "Evidence category": evidence["classification"],
        "Reported assertions": "; ".join(evidence["assertions"]),
        "Reported review status": "; ".join(reviews),
        "Reported conditions": "; ".join(dict.fromkeys(item for item in conditions if isinstance(item, str) and item)),
        "gnomAD alternate frequency": myvariant.get("allele_frequency"),
        "ML predicted class": prediction["predicted_label"] if prediction else None,
        "ML class probability": prediction["pathogenic_probability"] if prediction else None,
    }
