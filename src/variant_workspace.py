"""Bounded allele parsing and evidence summaries for the synthetic VCF workspace."""
from dataclasses import dataclass
import math
import re

MAX_BYTES = 256 * 1024
MAX_ALLELES = 20
CHROMOSOMES = tuple(map(str, range(1, 23))) + ("X", "Y", "MT")
LENGTHS = {
    "GRCh37": (249250621,243199373,198022430,191154276,180915260,171115067,159138663,146364022,141213431,135534747,135006516,133851895,115169878,107349540,102531392,90354753,81195210,78077248,59128983,63025520,48129895,51304566,155270560,59373566,16569),
    "GRCh38": (248956422,242193529,198295559,190214555,181538259,170805979,159345973,145138636,138394717,133797422,135086622,133275309,114364328,107043718,101991189,90338345,83257441,80373285,58617616,64444167,46709983,50818468,156040895,57227415,16569),
}
VCF_COLUMNS = ("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO")
RSID = re.compile(r"rs[0-9]{1,16}", re.IGNORECASE)
BASES = re.compile(r"[ACGT]{1,50}")


def chromosome_name(value):
    chromosome = value.upper().removeprefix("CHR")
    return "MT" if chromosome == "M" else chromosome


@dataclass(frozen=True)
class VariantAllele:
    assembly: str
    chromosome: str
    position: int
    ref: str
    alt: str
    rsid_hint: str = ""
    genotype: str = "unknown"

    @property
    def key(self):
        return f"{self.chromosome}:{self.position} {self.ref}>{self.alt}"

    @property
    def is_snv(self):
        return len(self.ref) == len(self.alt) == 1


_VALID_GT = re.compile(r"[01][/|][01]")


def _extract_gt(columns):
    if len(columns) < 10:
        return "unknown"
    fmt_fields = columns[8].split(":")
    if "GT" not in fmt_fields:
        return "unknown"
    gt_idx = fmt_fields.index("GT")
    sample_fields = columns[9].split(":")
    if gt_idx >= len(sample_fields):
        return "unknown"
    gt_val = sample_fields[gt_idx].strip()
    return gt_val if _VALID_GT.fullmatch(gt_val) else "unknown"


def _declared_builds(line):
    if line.startswith("##reference="):
        value = line.split("=", 1)[1]
    elif line.startswith("##contig="):
        match = re.search(r'[,<]assembly="?([^,>"]+)', line, re.IGNORECASE)
        value = match[1] if match else ""
    else:
        return set()
    return {
        "GRCh37" if label.lower() in ("grch37", "hg19") else "GRCh38"
        for label in re.findall(r"(?<![A-Za-z0-9])(?:GRCh37|GRCh38|hg19|hg38)(?![0-9])", value, re.IGNORECASE)
    }


def parse_synthetic_vcf(payload: bytes, assembly: str):
    """Return unique alleles and row issues. Sample columns and INFO are ignored."""
    if assembly not in LENGTHS:
        raise ValueError("Select GRCh37 or GRCh38.")
    if not payload or len(payload) > MAX_BYTES:
        raise ValueError("Use a non-empty uncompressed VCF up to 256 KiB.")
    try:
        lines = payload.decode("utf-8-sig").splitlines()
    except UnicodeDecodeError as exc:
        raise ValueError("The VCF must be UTF-8 text.") from exc
    if not lines or not re.fullmatch(r"##fileformat=VCFv4\.[0-5]", lines[0]):
        raise ValueError("Line 1 must declare VCF version 4.0 through 4.5.")
    header = None
    alleles = {}
    issues = []
    lengths = dict(zip(CHROMOSOMES, LENGTHS[assembly]))
    for number, line in enumerate(lines[1:], start=2):
        if not line:
            continue
        if line.startswith("##") and header is None:
            declared = _declared_builds(line)
            if declared and declared != {assembly}:
                raise ValueError(f"Line {number} declares a different genome assembly.")
            continue
        columns = line.split("\t")
        if header is None:
            if tuple(columns[:8]) != VCF_COLUMNS or (
                len(columns) != 8 and (len(columns) < 10 or columns[8] != "FORMAT")
            ):
                raise ValueError("The VCF needs a tab-separated #CHROM header with eight fixed fields.")
            header = len(columns)
            continue
        if len(columns) != header or line.startswith("#"):
            issues.append((number, "Column count does not match the VCF header."))
            continue
        chrom, position, rsid, ref, alternate = columns[:5]
        if columns[5] != ".":
            try:
                quality = float(columns[5])
            except ValueError:
                quality = math.nan
            if not math.isfinite(quality) or quality < 0:
                issues.append((number, "QUAL must be a finite nonnegative number or a dot."))
                continue
        chrom, ref = chromosome_name(chrom), ref.upper()
        if chrom not in lengths or not re.fullmatch(r"[0-9]{1,9}", position) or not BASES.fullmatch(ref):
            issues.append((number, "Unsupported chromosome, position, or REF."))
            continue
        position = int(position)
        if position < 1 or position + len(ref) - 1 > lengths[chrom]:
            issues.append((number, "The REF interval falls outside the selected chromosome."))
            continue
        hints = [identifier.lower() for identifier in rsid.split(";") if RSID.fullmatch(identifier)]
        genotype = _extract_gt(columns)
        for alt in alternate.upper().split(","):
            if not BASES.fullmatch(alt) or alt == ref:
                issues.append((number, "Skipped symbolic, ambiguous, or unchanged ALT."))
                continue
            key = (chrom, position, ref, alt)
            alleles.setdefault(key, VariantAllele(assembly, *key, hints[0] if len(hints) == 1 else "", genotype))
            if len(alleles) > MAX_ALLELES:
                raise ValueError(f"Each batch supports up to {MAX_ALLELES} distinct alleles.")
    if header is None:
        raise ValueError("The VCF is missing its #CHROM header.")
    return list(alleles.values()), issues


def parse_rsid_batch(text):
    tokens = list(dict.fromkeys(token.lower() for token in re.split(r"[\s,;]+", text.strip()) if token))
    if not tokens or len(tokens) > MAX_ALLELES or any(not RSID.fullmatch(token) for token in tokens):
        raise ValueError(f"Enter 1 to {MAX_ALLELES} valid rsIDs separated by spaces, commas, or new lines.")
    return tokens


_PATHOGENIC = {"pathogenic", "likely pathogenic"}
_BENIGN = {"benign", "likely benign"}
_UNCERTAIN = {"uncertain significance", "variant of uncertain significance"}


def clinical_evidence(significance):
    """Classify the report signal without assigning ACMG/AMP criteria or clinical classes."""
    values = significance if isinstance(significance, (list, tuple)) else [significance]
    terms = {
        term.strip().lower().replace("_", " ")
        for value in values if isinstance(value, str)
        for term in re.split(r"[/;,|]", value)
        if term.strip()
    } - {"not provided", "not specified", ".", "n/a"}
    if any("conflict" in term for term in terms) or (terms & _PATHOGENIC and terms & _BENIGN):
        classification = "Conflicting assertions"
    elif terms & _UNCERTAIN:
        classification = "Uncertain or mixed assertions"
    elif terms and terms <= _PATHOGENIC:
        classification = "Reported pathogenic direction"
    elif terms and terms <= _BENIGN:
        classification = "Reported benign direction"
    elif terms:
        classification = "Other or mixed assertions"
    else:
        classification = "Insufficient reported evidence"
    return {"classification": classification, "assertions": sorted(terms)}
