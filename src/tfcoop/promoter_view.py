"""Offline Streamlit viewer for the curated human CXCL8 promoter."""
from html import escape

import plotly.graph_objects as go
import streamlit as st

from tfcoop.dna import Promoter, scan
from tfcoop.evidence import load_promoter
from tfcoop.regulator_workspace import (
    regulator_picker,
    show_evidence_graph,
    show_nearest_neighbor,
)
from tfcoop.workspace_style import AMBER, GRID, TEAL, VIOLET, figure_theme

WINDOWS = {"Core proximal promoter": (-200, 50), "Extended promoter": (-1500, 100)}
TYPES = {
    "reporter_test": "Reporter test",
    "binding_observed": "Binding observed",
    "expression_perturbation": "Perturbation",
    "motif_prediction": "Motif prediction",
}
RESOLUTION_LABELS = {
    "base_pair_motif": "Sequence-resolved site",
    "chip_region": "ChIP amplicon",
    "gene_level": "Gene level · no verified interval",
}
SELECTION_KEY = "cxcl8_selected_feature"


def promoter_figure(features, selected, bounds, predictions):
    low, high = bounds
    fig = go.Figure()
    fig.add_vrect(x0=0, x1=high, fillcolor="#4598ea", opacity=0.15, line_width=0, layer="below")
    fig.add_annotation(x=high * 0.55, y=0, yshift=25, text="First exon", showarrow=False)
    fig.add_annotation(x=0, y=0, ax=0, ay=-42, text="TSS", arrowhead=2, font={"color": TEAL}, arrowcolor=TEAL)
    fig.add_shape(type="line", x0=low, x1=high, y0=0, y1=0, line={"color": "#7895b2", "width": 2})

    lane_ends = []
    chip_count = 0
    for row in sorted(features, key=lambda f: f["tss_start"]):
        start = max(low, row["tss_start"])
        end = min(high, row["tss_end"])
        chip = row["resolution"] == "chip_region"
        if chip:
            chip_count += 1
            lane = -chip_count
        else:
            gap = (high - low) * 0.075
            index = next((i for i, previous in enumerate(lane_ends) if previous + gap < start), len(lane_ends))
            if index == len(lane_ends):
                lane_ends.append(end)
            else:
                lane_ends[index] = end
            lane = index + 1
        color = (VIOLET if chip else TEAL) if row["id"] == selected else (
            "rgba(175,154,255,.42)" if chip else "rgba(89,232,207,.58)"
        )
        fig.add_bar(
            x=[end - start + 1], base=[start - 0.5], y=[lane], orientation="h", width=0.48,
            name=row["tf_family"], customdata=[row["id"]],
            marker={"color": color, "line": {"color": VIOLET if chip else TEAL, "width": 1}},
            hovertemplate=f"{escape(row['tf_family'])} · {RESOLUTION_LABELS[row['resolution']]}"
                          f"<br>{row['tss_start']:+d} to {row['tss_end']:+d} bp<extra></extra>",
        )
        if not chip:
            x = (start + end) / 2
            fig.add_shape(type="line", x0=x, x1=x, y0=0, y1=lane - .24,
                          line={"color": "#476a82", "width": 1}, layer="below")
        fig.add_annotation(x=(start + end) / 2, y=lane, yshift=15 if lane > 0 else -16,
                           text=row["tf_family"], showarrow=False, font={"color": "#C9D8EB", "size": 11})
    bottom = -chip_count - 0.8
    if predictions:
        fig.add_scatter(
            x=[hit["tss_offset"] for hit in predictions], y=[bottom] * len(predictions),
            text=[f"{hit['name']} · {hit['matrix']} · score {hit['score']:.2f}" for hit in predictions],
            mode="markers", marker={"symbol": "diamond-open", "color": AMBER, "size": 8},
            hovertemplate="%{text}<br>%{x:+d} bp<extra>Prediction</extra>",
        )
        bottom -= 0.45
    top = len(lane_ends) + 0.85
    figure_theme(fig)
    fig.update_layout(
        barmode="overlay", clickmode="event+select", showlegend=False,
        height=max(255, int((top - bottom) * 34) + 85),
        margin={"l": 12, "r": 12, "t": 24, "b": 48},
        xaxis={"range": [low - 0.5, high + 0.5], "title": "Position relative to TSS (bp)",
               "fixedrange": True, "gridcolor": GRID, "zeroline": False},
        yaxis={"range": [bottom, top], "visible": False, "fixedrange": True},
    )
    return fig


def inspect_chart_selection(chart_key, feature_ids):
    points = st.session_state[chart_key]["selection"]["points"]
    if points:
        feature_id = points[-1].get("customdata")
        if isinstance(feature_id, str) and feature_id in feature_ids:
            st.session_state[SELECTION_KEY] = feature_id


def show_observation(row):
    citation = row["citation"]
    badge = TYPES[row["evidence_type"]]
    detail = f"{row['direction']} · {RESOLUTION_LABELS[row['resolution']]}"
    st.markdown(
        f'<span class="assay-badge">{badge}</span> &nbsp;{escape(detail)}',
        unsafe_allow_html=True,
    )
    st.markdown(f"{row['assay']} · {row['cell_type']} · {row['stimulus']}")
    if row["subunits"]:
        st.caption("Subunits — " + ", ".join(row["subunits"]))
    st.write(row["result_summary"])
    st.markdown(f"[{citation['authors']} ({citation['year']}) · {citation['figure']}]({citation['url']})")


def show_reference(reference, feature, bounds):
    low = min(bounds[0], feature["tss_start"])
    high = max(bounds[1], feature["tss_end"])
    tss_index = reference["tss"] - reference["start"]
    lines = []
    for offset in range(low, high + 1, 60):
        end = min(offset + 59, high)
        before = max(offset, min(end + 1, feature["tss_start"]))
        after = max(before, min(end + 1, feature["tss_end"] + 1))
        sequence = reference["sequence"]
        prefix = sequence[tss_index + offset:tss_index + before]
        marked = sequence[tss_index + before:tss_index + after]
        suffix = sequence[tss_index + after:tss_index + end + 1]
        highlight = f'<mark>{marked}</mark>' if marked else ""
        lines.append(f"{offset:+5d}  {prefix}{highlight}{suffix}  {end:+d}")
    st.markdown(
        '<pre class="locus-sequence" aria-label="Promoter sequence with selected interval highlighted">'
        + "\n".join(lines) + "</pre>",
        unsafe_allow_html=True,
    )


def offline_predictions(reference, profiles, bounds):
    low, high = bounds
    start = reference["tss"] + low
    end = reference["tss"] + high
    left = start - reference["start"]
    region = Promoter(reference["assembly"], reference["ensembl_transcript"], reference["chrom"],
                      start, end, 1, reference["tss"], reference["sequence"][left:left + end - start + 1],
                      reference["sources"]["ensembl"])
    return [
        {**hit, "name": profile["name"]}
        for profile in profiles
        for hit in scan(region, profile["pfm"], profile["matrix_id"])
    ]


@st.cache_data(show_spinner=False)
def bundled_promoter():
    return load_promoter()


def show_promoter():
    bundle = bundled_promoter()
    reference = bundle["reference"]
    with st.container(key="locus_hero"):
        st.title("CXCL8 promoter")
        st.markdown(
            '<div class="locus-meta"><span>HUMAN · GRCh38</span>'
            f'<span>{reference["refseq_transcript"]}</span>'
            f'<span>{reference["ensembl_transcript"]}</span>'
            f'<span>chr4:{reference["tss"]:,} (+)</span></div>',
            unsafe_allow_html=True,
        )
    families = regulator_picker(bundle)
    locus, graph, model = st.tabs(["Promoter map", "Evidence graph", "Cooperativity"])
    with locus:
        show_locus(bundle, families)
    with graph:
        show_evidence_graph(bundle, families)
    with model:
        show_nearest_neighbor(bundle, families)


def show_locus(bundle, families):
    reference = bundle["reference"]
    canvas, details = st.columns([1.85, 1], gap="medium")
    with canvas, st.container(key="locus_map"):
        window_controls, prediction_controls = st.columns([1.65, 1], gap="small", vertical_alignment="center")
        with window_controls:
            window = st.radio("Promoter window", list(WINDOWS), horizontal=True, label_visibility="collapsed")
        with prediction_controls:
            show_predictions = st.checkbox("Show JASPAR motif predictions")
        bounds = WINDOWS[window]
        features = {
            row["id"]: row for row in bundle["features"]
            if row["tf_family"] in families and row["tss_start"] <= bounds[1] and row["tss_end"] >= bounds[0]
        }
        if st.session_state.get(SELECTION_KEY) not in features:
            st.session_state[SELECTION_KEY] = "nfkb" if "nfkb" in features else next(iter(features), None)
        selected = st.session_state[SELECTION_KEY]
        predictions = offline_predictions(reference, bundle["motif_profiles"], bounds) if show_predictions else []
        chart_key = f"cxcl8_map_{window}"
        st.plotly_chart(promoter_figure(features.values(), selected, bounds, predictions),
                        use_container_width=True, key=chart_key, selection_mode="points",
                        config={"displayModeBar": False},
                        on_select=lambda: inspect_chart_selection(chart_key, features))
        st.markdown(
            '<div class="locus-legend"><span><b class="site">■</b> Sequence-resolved site</span>'
            '<span><b class="chip">■</b> ChIP region</span>'
            + ('<span><b class="prediction">◇</b> JASPAR prediction</span>' if show_predictions else '')
            + '</div>', unsafe_allow_html=True,
        )
        if show_predictions:
            st.caption(f"{len(predictions)} outlined diamonds show predicted motif matches "
                       "from bundled JASPAR profiles (relative score ≥ 0.85).")
        if features:
            with st.expander("Reference sequence", expanded=True):
                show_reference(reference, features[selected], bounds)
    with details, st.container(key="locus_evidence"):
        if features:
            feature_id = st.selectbox(
                "Inspect a site or binding region", list(features), key=SELECTION_KEY,
                format_func=lambda key: f"{features[key]['tf_family']} · {RESOLUTION_LABELS[features[key]['resolution']]}",
            )
            show_feature_evidence(bundle, features[feature_id], bounds)
        else:
            st.subheader("Site evidence")
            st.info("Choose a regulator with a mapped feature in this window.")
    gene_rows = [row for row in bundle["observations"]
                 if row["resolution"] == "gene_level" and row["tf_family"] in families]
    if gene_rows:
        st.subheader("Gene-level evidence")
        for family in sorted({row["tf_family"] for row in gene_rows}):
            with st.expander(family):
                for row in gene_rows:
                    if row["tf_family"] == family:
                        show_observation(row)


def show_feature_evidence(bundle, feature, bounds):
    st.subheader(f"{feature['tf_family']} evidence")
    st.write(f"**{RESOLUTION_LABELS[feature['resolution']]}** · "
             f"{feature['chrom']}:{feature['start']:,}–{feature['end']:,} · "
             f"{feature['tss_start']:+d} to {feature['tss_end']:+d} bp from TSS")
    if feature["tss_start"] < bounds[0] or feature["tss_end"] > bounds[1]:
        st.caption("This region continues beyond the chart window.")
    st.caption(f"Paper coordinates · {feature['paper_coordinates']}")
    if feature["resolution"] == "base_pair_motif":
        st.code(feature["ref_seq"], language=None)

    observations = bundle["observations"]
    for row in observations:
        if row["feature_id"] == feature["id"]:
            show_observation(row)
    related = [row for row in observations
               if row["resolution"] == "gene_level" and row["tf_family"] == feature["tf_family"]]
    if related:
        st.markdown("**Related evidence without a verified interval**")
        for row in related:
            show_observation(row)
