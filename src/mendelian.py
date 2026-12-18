"""
Mendelian Inheritance Calculator for GeneRisk AI (educational prototype).

Supports Autosomal Dominant, Autosomal Recessive, X-Linked Recessive, and
X-Linked Dominant inheritance with Punnett square generation, conditional
offspring probabilities, and explicit biological limitations.
"""

from collections import Counter
from typing import Any, Dict, List

INHERITANCE_MODES = [
    "autosomal_dominant",
    "autosomal_recessive",
    "x_linked_recessive",
    "x_linked_dominant",
]

EDUCATIONAL_EXAMPLES = {
    "Cystic Fibrosis (CFTR)": {
        "mode": "autosomal_recessive",
        "parent1": "Aa",
        "parent2": "Aa",
        "note": "Two unaffected carrier parents (Aa x Aa) have a 25% conditional probability of an affected child (aa) and 50% carrier (Aa).",
    },
    "Sickle Cell Disease (HBB)": {
        "mode": "autosomal_recessive",
        "parent1": "Aa",
        "parent2": "Aa",
        "note": "Classic autosomal recessive example: Aa x Aa yields 25% AA (unaffected), 50% Aa (carrier/trait), 25% aa (affected).",
    },
    "Huntington's Disease (HTT)": {
        "mode": "autosomal_dominant",
        "parent1": "Aa",
        "parent2": "aa",
        "note": "One affected heterozygous parent (Aa) and one unaffected parent (aa) yield a 50% conditional probability of inheriting the A allele.",
    },
    "Hemophilia A (F8)": {
        "mode": "x_linked_recessive",
        "parent1": "X^A X^a",
        "parent2": "X^A Y",
        "note": "Carrier mother (X^A X^a) and unaffected father (X^A Y): 50% of sons (X^a Y) affected, 50% of daughters (X^A X^a) carriers.",
    },
}

LIMITATIONS_TEXT = (
    "Mendelian probabilities are conditional theoretical expectations assuming "
    "complete penetrance, single-gene causation, accurate parental genotypes, and "
    "no de novo mutations. X-linked calculations weight the modeled XX and XY outcomes equally. "
    "Real-world expression can be modified by incomplete "
    "penetrance, variable expressivity, modifier genes, and environmental factors."
)


def _autosomal_gametes(genotype: str) -> List[str]:
    if genotype not in ("AA", "Aa", "aa"):
        return []
    return [genotype[0], genotype[1]]


def _x_linked_mother_gametes(genotype: str) -> List[str]:
    mapping = {
        "X^A X^A": ["X^A", "X^A"],
        "X^A X^a": ["X^A", "X^a"],
        "X^a X^a": ["X^a", "X^a"],
    }
    return mapping.get(genotype, [])


def _x_linked_father_gametes(genotype: str) -> List[str]:
    mapping = {
        "X^A Y": ["X^A", "Y"],
        "X^a Y": ["X^a", "Y"],
    }
    return mapping.get(genotype, [])


def _normalize_autosomal_pair(g1: str, g2: str) -> str:
    return "".join(sorted([g1, g2]))  # 'A' < 'a' in ASCII, so 'AA', 'Aa', 'aa'


def _normalize_x_pair(g1: str, g2: str) -> str:
    if g2 == "Y":
        return f"{g1} Y"
    if g1 == "Y":
        return f"{g2} Y"
    pair = sorted([g1, g2])  # 'X^A' < 'X^a'
    return f"{pair[0]} {pair[1]}"


def calculate_mendelian_inheritance(
    mode: str, parent1_genotype: str, parent2_genotype: str
) -> Dict[str, Any]:
    """Compute Punnett square and conditional offspring probabilities."""
    if mode not in INHERITANCE_MODES:
        return {
            "status": "insufficient_information",
            "reason": f"Unsupported inheritance mode: {mode}",
        }

    if (
        not isinstance(parent1_genotype, str)
        or not isinstance(parent2_genotype, str)
        or not parent1_genotype.strip()
        or not parent2_genotype.strip()
        or "unknown" in parent1_genotype.lower()
        or "unknown" in parent2_genotype.lower()
    ):
        return {
            "status": "insufficient_information",
            "reason": "Parental genotype is unknown. Cannot compute Mendelian probabilities without both parental genotypes.",
        }

    if mode in ("autosomal_dominant", "autosomal_recessive"):
        parent1_genotype = "".join(sorted(parent1_genotype.strip()))
        parent2_genotype = "".join(sorted(parent2_genotype.strip()))
        g1 = _autosomal_gametes(parent1_genotype)
        g2 = _autosomal_gametes(parent2_genotype)
        if not g1 or not g2:
            return {
                "status": "insufficient_information",
                "reason": "Invalid autosomal genotype. Expected AA, Aa, or aa.",
            }
        punnett = [[_normalize_autosomal_pair(a, b) for b in g2] for a in g1]
        flat = [cell for row in punnett for cell in row]
        counts = Counter(flat)
        geno_probs = {k: round(v / 4.0, 4) for k, v in counts.items()}

        if mode == "autosomal_dominant":
            affected = (counts.get("AA", 0) + counts.get("Aa", 0)) / 4.0
            carrier = 0.0
            unaffected = counts.get("aa", 0) / 4.0
        else:
            affected = counts.get("aa", 0) / 4.0
            carrier = counts.get("Aa", 0) / 4.0
            unaffected = counts.get("AA", 0) / 4.0

    else:
        # X-linked: parent1 = mother, parent2 = father
        parent1_genotype = " ".join(sorted(parent1_genotype.split()))
        parent2_genotype = " ".join(sorted(parent2_genotype.split(), key=lambda allele: allele == "Y"))
        g1 = _x_linked_mother_gametes(parent1_genotype)
        g2 = _x_linked_father_gametes(parent2_genotype)
        if not g1 or not g2:
            return {
                "status": "insufficient_information",
                "reason": "Invalid X-linked genotype. Mother: X^A X^A / X^A X^a / X^a X^a; Father: X^A Y / X^a Y.",
            }
        punnett = [[_normalize_x_pair(a, b) for b in g2] for a in g1]
        flat = [cell for row in punnett for cell in row]
        counts = Counter(flat)
        geno_probs = {k: round(v / 4.0, 4) for k, v in counts.items()}

        if mode == "x_linked_recessive":
            # A = normal, a = recessive disease allele
            affected = (counts.get("X^a X^a", 0) + counts.get("X^a Y", 0)) / 4.0
            carrier = counts.get("X^A X^a", 0) / 4.0
            unaffected = (counts.get("X^A X^A", 0) + counts.get("X^A Y", 0)) / 4.0
        else:
            # X-linked dominant: A = dominant disease allele, a = normal
            affected = (
                counts.get("X^A X^A", 0)
                + counts.get("X^A X^a", 0)
                + counts.get("X^A Y", 0)
            ) / 4.0
            carrier = 0.0
            unaffected = (counts.get("X^a X^a", 0) + counts.get("X^a Y", 0)) / 4.0

    return {
        "status": "ok",
        "mode": mode,
        "parent1_genotype": parent1_genotype.strip(),
        "parent2_genotype": parent2_genotype.strip(),
        "parent1_gametes": g1,
        "parent2_gametes": g2,
        "punnett_square": punnett,
        "genotype_probabilities": geno_probs,
        "phenotype_probabilities": {
            "affected_conditional": round(affected, 4),
            "carrier_conditional": round(carrier, 4),
            "unaffected_conditional": round(unaffected, 4),
        },
        "limitations": LIMITATIONS_TEXT,
    }
