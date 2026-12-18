"""Validation and visualization for explicit, synthetic three-generation pedigrees."""
from collections import Counter
from html import escape
from itertools import product
import re

import plotly.graph_objects as go

GENOTYPES = ("Unknown", "0/0", "0/1", "1/1")
STATUSES = ("Unknown", "Affected", "Unaffected")
SEXES = ("Unknown", "Female", "Male")
PEDIGREE_FIELDS = ("ID", "Name", "Generation", "Parent 1", "Parent 2", "Sex", "Affected", "Genotype")


def pedigree_template():
    relationships = (
        ("G1", "Grandparent 1", 1, "", ""),
        ("G2", "Grandparent 2", 1, "", ""),
        ("G3", "Grandparent 3", 1, "", ""),
        ("G4", "Grandparent 4", 1, "", ""),
        ("P1", "Parent 1", 2, "G1", "G2"),
        ("P2", "Parent 2", 2, "G3", "G4"),
        ("I1", "Proband", 3, "P1", "P2"),
    )
    return [
        dict(zip(PEDIGREE_FIELDS, (*relative, "Unknown", "Unknown", "Unknown")))
        for relative in relationships
    ]


def normalize_pedigree(rows):
    if not 1 <= len(rows) <= 30:
        raise ValueError("Enter between 1 and 30 relatives.")
    family = {}
    for number, row in enumerate(rows, start=1):
        identity = str(row.get("ID") or "").strip().upper()
        if not re.fullmatch(r"[A-Z0-9_-]{1,12}", identity) or identity in family:
            raise ValueError(f"Row {number} needs a unique ID of up to 12 letters, digits, underscores or hyphens.")
        name = str(row.get("Name") or "").strip()
        if not name or len(name) > 60:
            raise ValueError(f"{identity} needs a synthetic name of up to 60 characters.")
        generation = row.get("Generation")
        if generation not in (1, 2, 3):
            raise ValueError(f"{identity} needs generation 1, 2, or 3.")
        person = {**row, "ID": identity, "Name": name, "Generation": int(generation)}
        for field in ("Parent 1", "Parent 2"):
            person[field] = str(row.get(field) or "").strip().upper()
        for field, allowed in (("Sex", SEXES), ("Affected", STATUSES), ("Genotype", GENOTYPES)):
            person[field] = str(row.get(field) or "Unknown")
            if person[field] not in allowed:
                raise ValueError(f"{identity} has an invalid {field.lower()} entry.")
        family[identity] = {key: person[key] for key in PEDIGREE_FIELDS}

    for identity, person in family.items():
        parent1, parent2 = person["Parent 1"], person["Parent 2"]
        if parent1 and parent1 == parent2:
            raise ValueError(f"{identity} lists the same parent twice.")
        for parent in (parent1, parent2):
            if parent and (parent not in family or family[parent]["Generation"] != person["Generation"] - 1):
                raise ValueError(f"Each parent of {identity} must exist in the preceding generation.")
    return list(family.values())


def summarize_pedigree(family):
    by_id = {person["ID"]: person for person in family}
    checks = []
    for child in family:
        parents = [by_id.get(child[key]) for key in ("Parent 1", "Parent 2")]
        if not all(parents) or any(person["Genotype"] == "Unknown" for person in [child, *parents]):
            continue
        possible = {
            "/".join(sorted(pair))
            for pair in product(*(parent["Genotype"].split("/") for parent in parents))
        }
        checks.append({
            "Child": child["ID"],
            "Parent 1": parents[0]["ID"],
            "Parent 2": parents[1]["ID"],
            "Genotype check": "Compatible" if child["Genotype"] in possible else "Incompatible",
        })
    return Counter(person["Affected"] for person in family), checks


def plot_pedigree(family):
    positions = {}
    for generation in (1, 2, 3):
        members = [person for person in family if person["Generation"] == generation]
        for index, person in enumerate(members):
            positions[person["ID"]] = (index - (len(members) - 1) / 2, generation)
    xs, ys = [], []
    for child in family:
        x, y = positions[child["ID"]]
        for parent in (child["Parent 1"], child["Parent 2"]):
            if parent:
                px, py = positions[parent]
                xs.extend((px, px, x, x, None))
                ys.extend((py, py + 0.5, py + 0.5, y, None))
    fig = go.Figure(go.Scatter(x=xs, y=ys, mode="lines", line={"color": "#667780"}, hoverinfo="skip", showlegend=False))
    symbols = {"Female": "circle", "Male": "square", "Unknown": "diamond"}
    colors = {"Affected": "#9B2944", "Unaffected": "#FFFFFF", "Unknown": "#A5B5C0"}
    for status in STATUSES:
        members = [person for person in family if person["Affected"] == status]
        if not members:
            continue
        points = [positions[person["ID"]] for person in members]
        fig.add_scatter(
            x=[point[0] for point in points], y=[point[1] for point in points], mode="markers+text",
            text=[f"{person['ID']} {escape(person['Name'])}" for person in members], textposition="top center",
            customdata=[[person["Sex"], person["Genotype"]] for person in members],
            hovertemplate="%{text}<br>Sex: %{customdata[0]}<br>Genotype: %{customdata[1]}<extra></extra>",
            name=status,
            marker={"size": 23, "symbol": [symbols[person["Sex"]] for person in members],
                    "color": colors[status], "line": {"color": "#253943", "width": 2}},
        )
    fig.update_layout(
        height=440, xaxis={"visible": False},
        yaxis={"range": [3.35, 0.55], "tickvals": [1, 2, 3], "ticktext": ["I", "II", "III"], "title": "Generation"},
    )
    return fig
