"""Shared evidence graph and nearest-neighbor scenario controls."""
import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from tfcoop.models import nearest_neighbor
from tfcoop.workspace_style import GRID, INK, MUTED, TEAL, VIOLET, figure_theme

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


def show_evidence_graph(bundle, families):
    st.subheader("Regulatory evidence graph")
    rows = [row for row in bundle["observations"] if row["tf_family"] in families]
    if not rows:
        st.info("Select regulators to show their links to CXCL8.")
        return
    ordered = sorted(families)
    count = len(ordered)
    positions = list(reversed(range(count)))
    middle = (count - 1) / 2
    figure = go.Figure()
    for y in positions:
        figure.add_shape(type="line", x0=.31, x1=.74, y0=y, y1=middle,
                         line={"color": "#416179", "width": 1.25}, layer="below")
    resolved = {row["tf_family"] for row in bundle["features"]}
    figure.add_scatter(
        x=[.3] * count, y=positions, text=ordered, mode="markers+text", textposition="middle left",
        marker={"size": 16, "color": [TEAL if family in resolved else VIOLET for family in ordered]},
        customdata=[sum(row["tf_family"] == family for row in rows) for family in ordered],
        hovertemplate="%{text}<br>%{customdata} curated observations<extra></extra>",
    )
    figure.add_scatter(x=[.76], y=[middle], text=["CXCL8"], textposition="middle right",
                       mode="markers+text", marker={"size": 22, "color": INK},
                       hovertemplate="CXCL8<extra></extra>")
    figure.update_layout(height=max(245, count * 36 + 65), showlegend=False,
                         xaxis={"visible": False, "range": [0, 1], "fixedrange": True},
                         yaxis={"visible": False, "range": [-.75, count - .25], "fixedrange": True})
    st.plotly_chart(figure_theme(figure), use_container_width=True, config={"displayModeBar": False})
    st.caption("Each edge represents curated evidence for a regulator–CXCL8 relationship.")
    st.dataframe([
        {"Regulator": row["tf_family"], "Assay": row["assay"], "Context": row["cell_type"],
         "Finding": row["result_summary"], "Paper": row["citation"]["url"]}
        for row in rows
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
