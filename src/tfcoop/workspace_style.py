"""Visual styling shared by the promoter workspace and research tools."""
import streamlit as st

INK = "#EAF3FD"
MUTED = "#9AADC4"
TEAL = "#59E8CF"
VIOLET = "#AF9AFF"
AMBER = "#F5C372"
GRID = "#26364C"
PANEL = "#101B2B"


def style():
    st.markdown("""
    <style>
      .block-container {max-width: 1550px; padding: 2.8rem 2.65rem 3rem}
      [data-testid="stHeader"] {background: transparent}
      [data-testid="stSidebar"] {border-right: 1px solid #25364b}
      .biotech-brand {display:flex; align-items:center; gap:.75rem; margin: .15rem 0 1.3rem}
      .biotech-mark {display:grid; place-items:center; width:2.35rem; height:2.35rem;
        border:1px solid #34796f; border-radius:.7rem; background:#123a39;
        color:#76f3db; font-size:.82rem; font-weight:800; letter-spacing:-.03em}
      .biotech-brand strong {font-size:1.07rem; letter-spacing:.015em}
      .biotech-brand small {display:block; color:#a0b4cb; font-size:.72rem}
      .st-key-locus_hero [data-testid="stVerticalBlockBorderWrapper"],
      .st-key-locus_hero {background:radial-gradient(ellipse at 90% 5%,#16423f 0%,transparent 56%),
        linear-gradient(125deg,#14243a,#101b2b); border-radius:1.15rem}
      .st-key-locus_hero {padding:1.25rem 1.7rem; border:1px solid #2b475a}
      .st-key-locus_hero h1 {font-size:clamp(2rem,4vw,3.15rem); letter-spacing:-.055em; line-height:1.06;
        padding:0; margin:0}
      .locus-meta {display:flex; flex-wrap:wrap; gap:.45rem; padding-top:.25rem}
      .locus-meta span {border-radius:.42rem; border:1px solid #34506a; background:#0a1626b0;
        padding:.23rem .52rem; color:#bdcde0; font: .72rem ui-monospace,monospace}
      .st-key-regulator_picker {padding:.8rem 1rem .7rem; background:#101b2b; border:1px solid #24354b;
        border-radius:.86rem}
      .st-key-regulator_picker [data-baseweb="tag"] {background:#1b4948; color:#bbfff1; border:1px solid #31756a}
      [data-testid="stTabs"] [data-baseweb="tab-list"] {gap:1.2rem; border-bottom:1px solid #26364c}
      [data-testid="stTabs"] button[role="tab"] {padding-left:.15rem; padding-right:.15rem; font-weight:650}
      .st-key-locus_map, .st-key-locus_evidence, .st-key-nn_output,
      .st-key-network_canvas, .st-key-network_inspector {
        border:1px solid #283951; border-radius:.85rem; padding:1rem 1.15rem; background:#101b2b}
      .st-key-locus_map h3, .st-key-locus_evidence h3, .st-key-nn_output h3 {letter-spacing:-.025em; padding-top:0}
      .locus-legend {display:flex; flex-wrap:wrap; gap:.5rem 1rem; color:#acc1d9; font-size:.74rem}
      .locus-legend b {padding-right:.22rem}
      .locus-legend .site {color:#59e8cf}
      .locus-legend .chip {color:#af9aff}
      .locus-legend .prediction {color:#f5c372}
      .assay-badge {display:inline-block; background:#203854; color:#d1e8ff; border:1px solid #345a81;
        border-radius:.35rem; padding:.13rem .4rem; font-size:.73rem; font-weight:660}
      .locus-sequence {overflow:auto; max-height:12rem; line-height:1.7; font-size:.75rem;
        background:#0b1421; color:#abc3dd; padding:.7rem; border-radius:.55rem; border:1px solid #2a3b52}
      .locus-sequence mark {background:#76efda; color:#102b31; border-radius:.18rem}
      @media (max-width: 780px) {
        .block-container {padding:2.8rem 1.05rem 2rem}
        .st-key-locus_hero {padding:1.15rem}
      }
    </style>
    """, unsafe_allow_html=True)


def figure_theme(figure):
    figure.update_layout(
        paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor="rgba(0,0,0,0)",
        font={"color": INK, "family": "Arial, sans-serif", "size": 12},
        hoverlabel={"bgcolor": "#172840", "font_color": INK, "bordercolor": GRID},
        margin={"l": 20, "r": 20, "t": 24, "b": 38},
    )
    figure.update_xaxes(gridcolor=GRID, zerolinecolor=GRID, tickfont={"color": MUTED})
    figure.update_yaxes(gridcolor=GRID, zerolinecolor=GRID, tickfont={"color": MUTED})
    return figure
