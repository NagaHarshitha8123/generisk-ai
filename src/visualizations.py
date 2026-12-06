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
        return "Highly Deleterious (>=30)", "#e06c75"
    if score >= 20:
        return "Deleterious (20-30)", "#e5c07b"
    return "Lower Predicted Impact (<20)", "#98c379"


def interpret_polyphen2(score: float) -> tuple[str, str]:
    """Return (interpretation, hex_color) for a PolyPhen2 HDIV score."""
    if score >= 0.85:
        return "Probably Damaging", "#e06c75"
    if score >= 0.15:
        return "Possibly Damaging", "#e5c07b"
    return "Benign (PolyPhen2)", "#98c379"


def interpret_sift(score: float) -> tuple[str, str]:
    """Return (interpretation, hex_color) for a SIFT score (lower = worse)."""
    if score < 0.05:
        return "Deleterious (<0.05)", "#e06c75"
    return "Tolerated (>=0.05)", "#98c379"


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
            text=f"{item['score']:.3f}<br>{item['interpretation']}",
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
        annotation_text="Reference Midpoint",
        annotation_position="right",
    )

    fig.update_layout(
        title="In-Silico Pathogenicity Scores (Not a Standalone Clinical Diagnosis)",
        xaxis_title="Prediction Algorithm",
        yaxis_title="Normalized Score (Higher = More Deleterious)",
        yaxis=dict(range=[0, 1.25]),
        showlegend=False,
        plot_bgcolor="rgba(250,250,250,0.5)",
        paper_bgcolor="rgba(0,0,0,0)",
        font=dict(color="#2c3e50"),
        height=450,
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
        color = "#98c379"
        description = "Present in >=5% of population"
    elif af_percent >= 0.5:
        category = "Low Frequency"
        color = "#61afef"
        description = "Present in 0.5-5% of population"
    elif af_percent >= 0.05:
        category = "Rare"
        color = "#e5c07b"
        description = "Present in 0.05-0.5% of population"
    else:
        category = "Very Rare"
        color = "#e06c75"
        description = "Present in <0.05% of population"

    # Clamp display value for log10 axis when af_percent == 0
    plot_x = max(af_percent, 0.001)

    fig = go.Figure()
    fig.add_trace(go.Bar(
        x=[100],
        y=["Allele Frequency"],
        orientation="h",
        marker=dict(color="#e8e8e8"),
        showlegend=False,
        hoverinfo="skip",
    ))
    fig.add_trace(go.Bar(
        x=[plot_x],
        y=["Allele Frequency"],
        orientation="h",
        marker=dict(color=color),
        text=f"{af_percent:.4f}%<br>{category}",
        textposition="outside",
        showlegend=False,
        hovertemplate=(
            f"<b>Allele Frequency</b><br>{af_percent:.4f}%<br>"
            f"{category}<br>{description}<extra></extra>"
        ),
    ))

    for threshold in (0.05, 0.5, 5.0):
        fig.add_vline(x=threshold, line_dash="dot", line_color="#5c6370", line_width=1)

    fig.update_layout(
        title=f"Population Allele Frequency: {category}",
        xaxis=dict(
            title="Frequency (%)",
            type="log",
            range=[-3, 2],
            gridcolor="#d0d0d0",
        ),
        yaxis=dict(showticklabels=False),
        plot_bgcolor="rgba(250,250,250,0.5)",
        paper_bgcolor="rgba(0,0,0,0)",
        font=dict(color="#2c3e50"),
        height=300,
        barmode="overlay",
    )
    return fig


def create_variant_impact_chart(fv: Dict) -> Optional[go.Figure]:
    """Create variant functional impact consensus summary."""
    predictions = []

    cadd = fv.get("cadd_phred")
    if cadd is not None:
        cadd_val = float(cadd)
        if cadd_val >= 30:
            predictions.append(("CADD", "Highly Deleterious", 2, "#e06c75"))
        elif cadd_val >= 20:
            predictions.append(("CADD", "Deleterious", 1, "#e5c07b"))
        else:
            predictions.append(("CADD", "Lower Impact (<20)", 0, "#98c379"))

    pp2 = fv.get("polyphen2_hdiv_score")
    if pp2 is not None:
        pp2_val = float(pp2)
        if pp2_val >= 0.85:
            predictions.append(("PolyPhen2", "Probably Damaging", 2, "#e06c75"))
        elif pp2_val >= 0.15:
            predictions.append(("PolyPhen2", "Possibly Damaging", 1, "#e5c07b"))
        else:
            predictions.append(("PolyPhen2", "Benign (PolyPhen2)", 0, "#98c379"))

    sift = fv.get("sift_score")
    if sift is not None:
        sift_val = float(sift)
        if sift_val < 0.05:
            predictions.append(("SIFT", "Deleterious", 2, "#e06c75"))
        else:
            predictions.append(("SIFT", "Tolerated", 0, "#98c379"))

    if not predictions:
        return None

    impact_scores = [p[2] for p in predictions]
    avg_impact = sum(impact_scores) / len(impact_scores)

    if avg_impact >= 1.5:
        consensus = "Predominantly Damaging (In-Silico)"
        consensus_color = "#e06c75"
    elif avg_impact >= 0.7:
        consensus = "Mixed / Uncertain (In-Silico)"
        consensus_color = "#e5c07b"
    else:
        consensus = "Predominantly Tolerated (In-Silico)"
        consensus_color = "#98c379"

    fig = go.Figure()
    for algo, pred, _, col in predictions:
        fig.add_trace(go.Bar(
            x=[algo],
            y=[1],
            name=algo,
            marker_color=col,
            text=pred,
            textposition="inside",
            textfont=dict(color="white", size=12),
            hovertemplate=f"<b>{algo}</b><br>{pred}<extra></extra>",
            showlegend=False,
        ))

    fig.update_layout(
        title=f"In-Silico Algorithm Consensus: <b>{consensus}</b>",
        title_font_color=consensus_color,
        xaxis_title="Prediction Algorithm",
        yaxis=dict(showticklabels=False, showgrid=False),
        plot_bgcolor="rgba(250,250,250,0.5)",
        paper_bgcolor="rgba(0,0,0,0)",
        font=dict(color="#2c3e50"),
        height=400,
        barmode="group",
    )

    fig.add_annotation(
        text=f"Agreement: {len([s for s in impact_scores if s >= 1])}/{len(impact_scores)} predict damaging",
        xref="paper",
        yref="paper",
        x=0.5,
        y=-0.15,
        showarrow=False,
        font=dict(size=11, color="#5c6370"),
    )
    return fig
