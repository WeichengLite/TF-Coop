"""Shared evidence graph and nearest-neighbor scenario controls."""
from html import escape

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from tfcoop.models import nearest_neighbor
from tfcoop.workspace_style import GRID, INK, MUTED, TEAL, VIOLET, figure_theme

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
GRAPH_FOCUS = "cxcl8_graph_selected_regulator"
GRAPH_PICKER = "cxcl8_graph_focus"
GRAPH_CHART = "cxcl8_evidence_network"
GRAPH_STYLES = {
    "base_pair_motif": ("Sequence-resolved", TEAL, "solid"),
    "chip_region": ("ChIP region", VIOLET, "solid"),
    "gene_level": ("Gene-level evidence", "#90AED1", "dot"),
}

DEFAULT_FAMILIES = ("AP-1", "C/EBP", "NF-κB")
FAMILY_STATE = "cxcl8_regulator_families"
PICKER_KEY = "cxcl8_regulator_picker"


def remember_families():
    st.session_state[FAMILY_STATE] = st.session_state[PICKER_KEY]


def regulator_picker(bundle):
    families = sorted({row["tf_family"] for row in bundle["observations"]})
    current = [family for family in st.session_state.get(FAMILY_STATE, DEFAULT_FAMILIES) if family in families]
    if PICKER_KEY not in st.session_state:
        st.session_state[PICKER_KEY] = current
    with st.container(key="regulator_picker"):
        return st.multiselect(
            "Regulators in this workspace", families, key=PICKER_KEY, on_change=remember_families,
            placeholder="Choose regulators to display",
            help="Selections update the promoter, evidence graph, and sequence-resolved model inputs.",
        )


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


def graph_resolution(bundle):
    tiers = {feature["tf_family"]: "chip_region" for feature in bundle["features"]}
    tiers.update({feature["tf_family"]: "base_pair_motif" for feature in bundle["features"]
                  if feature["resolution"] == "base_pair_motif"})
    return tiers


def evidence_graph_figure(grouped, tiers, focus):
    names = list(grouped)
    positions = list(reversed(range(len(names))))
    middle = (len(names) - 1) / 2
    figure = go.Figure()
    for name, y in zip(names, positions):
        label, color, dash = GRAPH_STYLES[tiers.get(name, "gene_level")]
        active = name == focus
        figure.add_shape(
            type="path", path=f"M .425,{y} C .56,{y} .59,{middle} .735,{middle}",
            line={"color": color, "width": 3 if active else 1.5, "dash": dash},
            opacity=1 if active else .52, layer="below",
        )
        figure.add_bar(
            x=[.4], base=[.026], y=[y], width=.65, orientation="h", customdata=[name],
            marker={"color": "#20384A" if active else "#132135",
                    "line": {"color": color if active else "#30465D", "width": 1.5 if active else 1}},
            hovertemplate=f"<b>{escape(name)}</b><br>{label}<br>{len(grouped[name])} observations<extra></extra>",
        )
        node_label = "GR / NR3C1" if name == "Glucocorticoid receptor" else name
        figure.add_annotation(
            x=.054, y=y, text=f"<b>{escape(node_label)}</b>", showarrow=False,
            xanchor="left", align="left", font={"color": INK, "size": 12},
        )
        figure.add_annotation(
            x=.397, y=y, text=str(len(grouped[name])), showarrow=False, xanchor="right",
            font={"color": color, "size": 11}, bgcolor="#0E1A29", bordercolor="#314458", borderpad=3,
        )

    figure.add_shape(
        type="rect", x0=.735, x1=.975, y0=middle - .48, y1=middle + .48,
        fillcolor="#123B3A", line={"color": TEAL, "width": 1.3},
    )
    figure.add_annotation(
        x=.855, y=middle, text="<b>CXCL8</b><br>Target gene", showarrow=False,
        align="center", font={"size": 13, "color": "#D8FBEF"},
    )
    figure.update_layout(
        barmode="overlay", clickmode="event+select", showlegend=False, height=max(230, len(names) * 46 + 35),
        xaxis={"visible": False, "range": [0, 1], "fixedrange": True},
        yaxis={"visible": False, "range": [-.69, len(names) - .31], "fixedrange": True},
    )
    figure_theme(figure)
    figure.update_layout(margin={"l": 3, "r": 3, "t": 10, "b": 10})
    return figure


def focus_graph_node(families):
    points = st.session_state[GRAPH_CHART]["selection"]["points"]
    if points and points[-1].get("customdata") in families:
        st.session_state[GRAPH_FOCUS] = points[-1]["customdata"]


def remember_graph_focus():
    st.session_state[GRAPH_FOCUS] = st.session_state[GRAPH_PICKER]


def show_evidence_graph(bundle, families):
    st.subheader("Regulatory evidence graph")
    if not families:
        st.info("Select regulators to show their links to CXCL8.")
        return
    grouped = {family: [] for family in sorted(families)}
    for row in bundle["observations"]:
        if row["tf_family"] in grouped:
            grouped[row["tf_family"]].append(row)
    tiers = graph_resolution(bundle)
    if st.session_state.get(GRAPH_FOCUS) not in grouped:
        st.session_state[GRAPH_FOCUS] = "NF-κB" if "NF-κB" in grouped else next(iter(grouped))

    canvas, detail = st.columns([1.65, 1], gap="medium")
    with canvas, st.container(key="network_canvas"):
        st.caption(f"{len(grouped)} regulators   ·   {sum(map(len, grouped.values()))} linked observations")
        st.plotly_chart(
            evidence_graph_figure(grouped, tiers, st.session_state[GRAPH_FOCUS]),
            key=GRAPH_CHART, use_container_width=True, config={"displayModeBar": False},
            selection_mode="points", on_select=lambda: focus_graph_node(grouped),
        )
        legend = "".join(
            f'<span><b style="color:{color}">●</b> {label}</span>'
            for label, color, _ in GRAPH_STYLES.values()
        )
        st.markdown(f'<div class="locus-legend">{legend}</div>', unsafe_allow_html=True)
        st.caption("Edges connect published evidence to CXCL8. Color shows the most precise mapped evidence for each regulator.")

    with detail, st.container(key="network_inspector"):
        st.session_state[GRAPH_PICKER] = st.session_state[GRAPH_FOCUS]
        focus = st.selectbox("Inspect a regulator", list(grouped), key=GRAPH_PICKER, on_change=remember_graph_focus)
        st.markdown(f"#### {focus} → CXCL8")
        observations = grouped[focus]
        papers = {row["citation"]["pmid"] or row["citation"]["doi"] for row in observations}
        publication_label = "publication" if len(papers) == 1 else "publications"
        st.caption(f"{len(papers)} {publication_label} · {GRAPH_STYLES[tiers.get(focus, 'gene_level')][0]}")
        first = next((row for row in observations if row["resolution"] != "gene_level"), observations[0])
        show_observation(first)
        if len(observations) > 1:
            with st.expander("More observations"):
                for row in observations:
                    if row is not first:
                        show_observation(row)

    with st.expander("All selected observations"):
        st.dataframe([
            {"Regulator": row["tf_family"], "Assay": row["assay"], "Context": row["cell_type"],
             "Finding": row["result_summary"], "Paper": row["citation"]["url"]}
            for rows in grouped.values() for row in rows
        ], hide_index=True, use_container_width=True, column_config={"Paper": st.column_config.LinkColumn("Paper")})


def show_nearest_neighbor(bundle, families):
    sites = sorted((row for row in bundle["features"] if row["resolution"] == "base_pair_motif"),
                   key=lambda row: row["start"])
    enabled = np.array([row["tf_family"] in families for row in sites])
    st.subheader("Nearest-neighbor cooperativity")
    st.caption("Equilibrium scenario · Illustrative parameters in kBT")
    omitted = sorted(set(families) - {row["tf_family"] for row in sites})
    if omitted:
        st.caption("Sequence-resolved model inputs are unavailable for " + ", ".join(omitted) + ".")
    if not enabled.any():
        st.info("Select AP-1, C/EBP, or NF-κB to explore promoter occupancy.")
        return
    controls, output = st.columns([.92, 1.7], gap="large")
    activities = np.zeros(len(sites))
    binding = np.zeros(len(sites))
    with controls:
        coupling = st.slider("Neighbor coupling ΔG (kBT)", -4.0, 4.0, -1.0, .25,
                             help="Negative values favor joint occupancy. Zero gives independent binding.")
        st.caption(f"Neighbor affinity multiplier α = {np.exp(-coupling):.2f}×")
        with st.expander("Activity and intrinsic binding"):
            for index, row in enumerate(sites):
                if enabled[index]:
                    family = row["tf_family"]
                    st.markdown(f"**{family}** · {row['tss_start']:+d} bp")
                    activities[index] = st.number_input(f"{family} activity", 0.0, 10.0, 1.0, .1,
                                                        key=f"nn_activity_{row['id']}")
                    binding[index] = st.number_input(f"{family} intrinsic ΔG (kBT)", -6.0, 6.0, 0.0, .25,
                                                     key=f"nn_binding_{row['id']}")
                else:
                    st.caption(f"{row['tf_family']} · unoccupied in this scenario")
        active_edges = [f"{left['tf_family']} ↔ {right['tf_family']}"
                        for (left, right), (a, b) in zip(zip(sites, sites[1:]), zip(enabled, enabled[1:])) if a and b]
        edges = " · ".join(active_edges) if active_edges else "None"
        st.caption(f"Modeled neighboring pairs · {edges}")

    states, coupled, occupancy = nearest_neighbor(activities, binding, [coupling] * (len(sites) - 1))
    _, independent, independent_occupancy = nearest_neighbor(activities, binding, np.zeros(len(sites) - 1))
    counts = states.sum(axis=1)
    n = np.arange(enabled.sum() + 1)
    figure = go.Figure([
        go.Bar(x=n, y=np.bincount(counts, weights=coupled)[n], name="Selected coupling", marker_color=TEAL),
        go.Bar(x=n, y=np.bincount(counts, weights=independent)[n], name="Independent (ΔG = 0)",
               marker_color=GRID, marker_line={"color": MUTED, "width": 1}),
    ])
    figure.update_layout(barmode="group", height=265,
                         xaxis={"title": "Occupied sites", "dtick": 1},
                         yaxis={"title": "Probability", "tickformat": ".0%", "range": [0, 1]},
                         legend={"orientation": "h", "y": 1.14, "font": {"size": 10}})
    with output, st.container(key="nn_output"):
        st.markdown("**Occupancy distribution**")
        st.plotly_chart(figure_theme(figure), use_container_width=True, config={"displayModeBar": False})
        st.dataframe(pd.DataFrame([
            {"Site": row["tf_family"], "Selected coupling": f"{occupancy[i]:.1%}",
             "Independent": f"{independent_occupancy[i]:.1%}"}
            for i, row in enumerate(sites) if enabled[i]
        ]), hide_index=True, use_container_width=True)
    with st.expander("Microstates and model assumptions"):
        allowed = ~states[:, ~enabled].any(axis=1)
        st.dataframe([
            {"Occupied": " + ".join(row["tf_family"] for bit, row in zip(state, sites) if bit) or "Unbound",
             "Selected coupling": f"{p:.2%}", "Independent": f"{p0:.2%}"}
            for state, p, p0 in zip(states[allowed], coupled[allowed], independent[allowed])
        ], hide_index=True, use_container_width=True)
        st.latex(r"w(s)=\exp\left[\sum_i s_i(\ln a_i-\Delta g_i) - \sum_i J_i s_i s_{i+1}\right],\quad "
                 r"P(s)=\frac{w(s)}{\sum_{s'}w(s')}")
        st.markdown(
            "This open-chain model uses fixed genomic order. Deselecting a site sets its activity to zero "
            "and preserves its position. The weights follow the occupancy-state method in "
            "[Li et al. (2022)](https://doi.org/10.1002/pro.4424). The scenario uses user-set energies, "
            "since the curated evidence does not calibrate CXCL8 affinities or couplings."
        )
