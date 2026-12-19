"""
Visualization helpers for Genetic Data Explorer / GeneRisk AI.

Provides Plotly charts for variant pathogenicity scores, population allele
frequency spectrum, and multi-algorithm consensus.
"""

from typing import Dict, Optional
import plotly.graph_objects as go


def interpret_cadd(score: float) -> tuple[str, str]:
    """Return (interpretation, hex_color) for a CADD PHRED score.

    Note: A CADD PHRED score < 20 indicates lower predicted deleteriousness
    relative to the top 1% of substitutions, NOT a clinical 'Benign' call.
    """
    if score >= 30:
        return "Highly Deleterious (>=30)", "#A33855"
    if score >= 20:
        return "Deleterious (20-30)", "#AC691A"
    return "Lower Predicted Impact (<20)", "#168178"


def interpret_polyphen2(score: float) -> tuple[str, str]:
    """Return (interpretation, hex_color) for a PolyPhen2 HDIV score."""
    if score >= 0.85:
        return "Probably Damaging", "#A33855"
    if score >= 0.15:
        return "Possibly Damaging", "#AC691A"
    return "Benign (PolyPhen2)", "#168178"


def interpret_sift(score: float) -> tuple[str, str]:
    """Return (interpretation, hex_color) for a SIFT score (lower = worse)."""
    if score < 0.05:
        return "Deleterious (<0.05)", "#A33855"
    return "Tolerated (>=0.05)", "#168178"


def create_pathogenicity_chart(fv: Dict) -> Optional[go.Figure]:
    """Create enhanced pathogenicity scores chart with explicit None checks."""
    scores_data = []

    cadd = fv.get("cadd_phred")
    if cadd is not None:
        interpretation, color = interpret_cadd(float(cadd))
        scores_data.append({
            "name": "CADD PHRED",
            "score": float(cadd),
            "normalized": min(float(cadd) / 40.0, 1.0),
            "interpretation": interpretation,
            "color": color,
        })

    pp2 = fv.get("polyphen2_hdiv_score")
    if pp2 is not None:
        interpretation, color = interpret_polyphen2(float(pp2))
        scores_data.append({
            "name": "PolyPhen2",
            "score": float(pp2),
            "normalized": float(pp2),
            "interpretation": interpretation,
            "color": color,
        })

    sift = fv.get("sift_score")
    if sift is not None:
        interpretation, color = interpret_sift(float(sift))
        scores_data.append({
            "name": "SIFT",
            "score": float(sift),
            "normalized": 1.0 - float(sift),
            "interpretation": interpretation,
            "color": color,
        })

    if not scores_data:
        return None

    fig = go.Figure()
    for item in scores_data:
        fig.add_trace(go.Bar(
            name=item["name"],
            x=[item["name"]],
            y=[item["normalized"]],
            marker_color=item["color"],
            text=f"{item['score']:.3f}",
            textposition="outside",
            hovertemplate=(
                f"<b>{item['name']}</b><br>"
                f"Score: {item['score']:.3f}<br>"
                f"{item['interpretation']}<extra></extra>"
            ),
        ))

    fig.add_hline(
        y=0.5,
        line_dash="dash",
        line_color="#5c6370",
    )

    fig.update_layout(
        title="Computational prediction scores",
        yaxis_title="Normalized impact",
        yaxis=dict(range=[0, 1.25]),
        showlegend=False,
        plot_bgcolor="rgba(250,250,250,0.5)",
        paper_bgcolor="rgba(0,0,0,0)",
        font=dict(color="#2c3e50"),
        height=350,
        margin=dict(l=8, r=12, t=48, b=12),
    )
    return fig


def create_allele_frequency_chart(fv: Dict) -> Optional[go.Figure]:
    """Create allele frequency visualization with ACMG-style rarity classification."""
    bravo_af = fv.get("bravo_af")
    if bravo_af is None:
        return None

    af_percent = float(bravo_af) * 100.0

    if af_percent >= 5.0:
        category = "Common"
        color = "#168178"
        description = "Present in >=5% of population"
    elif af_percent >= 0.5:
        category = "Low Frequency"
        color = "#416A9A"
        description = "Present in 0.5-5% of population"
    elif af_percent >= 0.05:
        category = "Rare"
        color = "#AC691A"
        description = "Present in 0.05-0.5% of population"
    else:
        category = "Very Rare"
        color = "#A33855"
        description = "Present in <0.05% of population"

    # Clamp display value for log10 axis when af_percent == 0
    plot_x = max(af_percent, 0.001)

    fig = go.Figure(go.Scatter(
        x=[plot_x], y=[0], mode="markers",
        marker={"size": 15, "color": color, "line": {"width": 1, "color": "white"}},
        hovertemplate=f"{af_percent:.4g}% ? {category}<br>{description}<extra></extra>",
    ))
    for threshold in (0.05, 0.5, 5.0):
        fig.add_vline(x=threshold, line_dash="dot", line_color="#8197A6", line_width=1)
    fig.update_layout(
        title=f"{af_percent:.4g}% ? {category}",
        xaxis={"title": "Alternate-allele frequency (%) ? log scale", "type": "log", "range": [-3.15, 2.1],
               "tickvals": [0.001, 0.05, 0.5, 5, 100]},
        yaxis={"visible": False, "range": [-0.8, 0.8]},
        height=245, margin={"l": 10, "r": 15, "t": 50, "b": 42},
    )
    return fig


def create_variant_impact_chart(fv: Dict) -> Optional[go.Figure]:
    """Create variant functional impact consensus summary."""
    predictions = []

    cadd = fv.get("cadd_phred")
    if cadd is not None:
        cadd_val = float(cadd)
        if cadd_val >= 30:
            predictions.append(("CADD", "Highly Deleterious", 2, "#A33855"))
        elif cadd_val >= 20:
            predictions.append(("CADD", "Deleterious", 1, "#AC691A"))
        else:
            predictions.append(("CADD", "Lower Impact (<20)", 0, "#168178"))

    pp2 = fv.get("polyphen2_hdiv_score")
    if pp2 is not None:
        pp2_val = float(pp2)
        if pp2_val >= 0.85:
            predictions.append(("PolyPhen2", "Probably Damaging", 2, "#A33855"))
        elif pp2_val >= 0.15:
            predictions.append(("PolyPhen2", "Possibly Damaging", 1, "#AC691A"))
        else:
            predictions.append(("PolyPhen2", "Benign (PolyPhen2)", 0, "#168178"))

    sift = fv.get("sift_score")
    if sift is not None:
        sift_val = float(sift)
        if sift_val < 0.05:
            predictions.append(("SIFT", "Deleterious", 2, "#A33855"))
        else:
            predictions.append(("SIFT", "Tolerated", 0, "#168178"))

    if not predictions:
        return None

    impact_scores = [p[2] for p in predictions]
    avg_impact = sum(impact_scores) / len(impact_scores)

    if avg_impact >= 1.5:
        consensus = "Predominantly Damaging (In-Silico)"
        consensus_color = "#A33855"
    elif avg_impact >= 0.7:
        consensus = "Mixed / Uncertain (In-Silico)"
        consensus_color = "#AC691A"
    else:
        consensus = "Predominantly Tolerated (In-Silico)"
        consensus_color = "#168178"

    fig = go.Figure(go.Scatter(
        x=[impact for _, _, impact, _ in predictions],
        y=[algorithm for algorithm, _, _, _ in predictions],
        mode="markers",
        marker={"size": 14, "color": [color for _, _, _, color in predictions]},
        text=[label for _, label, _, _ in predictions],
        hovertemplate="%{y}: %{text}<extra></extra>",
    ))
    fig.update_layout(
        title={"text": consensus, "font": {"size": 15, "color": consensus_color}},
        xaxis={"tickvals": [0, 1, 2], "ticktext": ["Lower", "Intermediate", "Higher"], "range": [-0.25, 2.25]},
        yaxis={"automargin": True, "autorange": "reversed"},
        height=245, margin={"l": 6, "r": 10, "t": 50, "b": 30},
    )
    return fig


def create_mendelian_probability_chart(probs: Dict[str, float], title: str = "Conditional Offspring Probabilities") -> go.Figure:
    """Create a bar chart for conditional Mendelian offspring probabilities (%)."""
    labels = ["Affected", "Carrier", "Unaffected"]
    values = [
        float(probs.get("affected_conditional", 0.0)) * 100.0,
        float(probs.get("carrier_conditional", 0.0)) * 100.0,
        float(probs.get("unaffected_conditional", 0.0)) * 100.0,
    ]
    fig = go.Figure(
        go.Bar(
            x=labels,
            y=values,
            marker_color=["#e06c75", "#e5c07b", "#98c379"],
            text=[f"{v:.1f}%" for v in values],
            textposition="outside",
        )
    )
    fig.update_layout(
        title=title,
        yaxis=dict(title="Probability (%)", range=[0, 115]),
        plot_bgcolor="rgba(250,250,250,0.5)",
        paper_bgcolor="rgba(0,0,0,0)",
        height=320,
    )
    return fig
