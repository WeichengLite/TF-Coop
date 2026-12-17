"""Offline Streamlit viewer for the curated human CXCL8 promoter."""
from html import escape

import plotly.graph_objects as go
import streamlit as st

from tfcoop.dna import Promoter, scan
from tfcoop.evidence import load_promoter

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
    fig.add_vrect(x0=0, x1=high, fillcolor="#60a5fa", opacity=0.13, line_width=0, layer="below")
    fig.add_annotation(x=high * 0.55, y=0, yshift=25, text="First exon", showarrow=False)
    fig.add_annotation(x=0, y=0, ax=0, ay=-42, text="TSS", arrowhead=2, font={"color": "#167778"})
    fig.add_shape(type="line", x0=low, x1=high, y0=0, y1=0, line={"color": "#64748b", "width": 2})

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
        color = ("#145e9e" if row["id"] == selected else
                 ("rgba(88, 80, 176, .4)" if chip else "#168681"))
        fig.add_bar(
            x=[end - start + 1], base=[start - 0.5], y=[lane], orientation="h", width=0.48,
            name=row["tf_family"], customdata=[row["id"]], marker_color=color,
            hovertemplate=f"{escape(row['tf_family'])} · {RESOLUTION_LABELS[row['resolution']]}"
                          f"<br>{row['tss_start']:+d} to {row['tss_end']:+d} bp<extra></extra>",
        )
        if not chip:
            x = (start + end) / 2
            fig.add_shape(type="line", x0=x, x1=x, y0=0, y1=lane - .24,
                          line={"color": "#94a3b8", "width": 1}, layer="below")
        fig.add_annotation(x=(start + end) / 2, y=lane, yshift=15 if lane > 0 else -16,
                           text=row["tf_family"], showarrow=False)
    bottom = -chip_count - 0.8
    if predictions:
        fig.add_scatter(
            x=[hit["tss_offset"] for hit in predictions], y=[bottom] * len(predictions),
            text=[f"{hit['name']} · {hit['matrix']} · score {hit['score']:.2f}" for hit in predictions],
            mode="markers", marker={"symbol": "diamond-open", "color": "#ad6a20", "size": 8},
            hovertemplate="%{text}<br>%{x:+d} bp<extra>Prediction</extra>",
        )
        bottom -= 0.45
    top = len(lane_ends) + 0.85
    fig.update_layout(
        barmode="overlay", clickmode="event+select", showlegend=False,
        height=max(260, int((top - bottom) * 43) + 95),
        margin={"l": 12, "r": 12, "t": 24, "b": 48},
        xaxis={"range": [low - 0.5, high + 0.5], "title": "Position relative to TSS (bp)", "fixedrange": True},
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
        '<span style="background:#dcecf6;color:#123855;border-radius:.35rem;'
        f'padding:.12rem .38rem;font-weight:600">{badge}</span> &nbsp;{escape(detail)}',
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
        highlight = f'<mark style="background:#fce294;color:#19364b;">{marked}</mark>' if marked else ""
        lines.append(f"{offset:+5d}  {prefix}{highlight}{suffix}  {end:+d}")
    st.markdown(
        '<pre aria-label="Promoter sequence with selected interval highlighted" '
        'style="overflow:auto;max-height:14rem;line-height:1.6;">' + "\n".join(lines) + "</pre>",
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
    st.title("CXCL8 promoter")
    st.caption(f"Human · GRCh38 · {reference['refseq_transcript']} / {reference['ensembl_transcript']} · "
               f"chr4:{reference['tss']:,} (+) at the transcription start")
    window = st.radio("Promoter window", list(WINDOWS), horizontal=True)
    bounds = WINDOWS[window]
    show_predictions = st.checkbox("Show JASPAR motif predictions")
    features = {
        row["id"]: row for row in bundle["features"]
        if row["tss_start"] <= bounds[1] and row["tss_end"] >= bounds[0]
    }
    if st.session_state.get(SELECTION_KEY) not in features:
        st.session_state[SELECTION_KEY] = "nfkb" if "nfkb" in features else next(iter(features))
    selected = st.session_state[SELECTION_KEY]
    predictions = offline_predictions(reference, bundle["motif_profiles"], bounds) if show_predictions else []
    chart_key = f"cxcl8_map_{window}"
    st.plotly_chart(promoter_figure(features.values(), selected, bounds, predictions),
                    use_container_width=True, key=chart_key, selection_mode="points",
                    on_select=lambda: inspect_chart_selection(chart_key, features))
    st.caption("Teal spans mark sequence-resolved sites. Purple bars show ChIP regions. Blue marks your selection.")
    if show_predictions:
        st.caption(f"{len(predictions)} outlined diamonds show predicted motif matches "
                   "from bundled JASPAR profiles (relative score ≥ 0.85).")
    feature_id = st.selectbox(
        "Inspect a site or binding region", list(features), key=SELECTION_KEY,
        format_func=lambda key: f"{features[key]['tf_family']} · {RESOLUTION_LABELS[features[key]['resolution']]}",
    )
    feature = features[feature_id]
    st.subheader(f"{feature['tf_family']} evidence")
    st.write(f"**{RESOLUTION_LABELS[feature['resolution']]}** · "
             f"{feature['chrom']}:{feature['start']:,}–{feature['end']:,} · "
             f"{feature['tss_start']:+d} to {feature['tss_end']:+d} bp from TSS")
    if feature["tss_start"] < bounds[0] or feature["tss_end"] > bounds[1]:
        st.caption("The selected region extends beyond this chart window. The sequence below includes both ends.")
    st.caption(f"Paper coordinates — {feature['paper_coordinates']}. Genomic coordinates are 1-based inclusive.")
    if feature["resolution"] == "base_pair_motif":
        st.code(feature["ref_seq"], language=None)
    show_reference(reference, feature, bounds)

    observations = bundle["observations"]
    for row in observations:
        if row["feature_id"] == feature_id:
            show_observation(row)
    related = [row for row in observations
               if row["resolution"] == "gene_level" and row["tf_family"] == feature["tf_family"]]
    if related:
        st.markdown("**Related evidence without a verified interval**")
        for row in related:
            show_observation(row)

    st.subheader("Gene-level evidence")
    gene_rows = [row for row in observations if row["resolution"] == "gene_level"]
    for family in sorted({row["tf_family"] for row in gene_rows}):
        with st.expander(family):
            for row in gene_rows:
                if row["tf_family"] == family:
                    show_observation(row)
