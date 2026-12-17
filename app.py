"""Run with streamlit run app.py."""
import json
import re
from dataclasses import asdict

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from tfcoop.dna import motifs, overlaps, promoter, synthetic_motif_example, transcripts
from tfcoop.evidence import (
    CONFIG,
    HYPOTHESIS,
    PREDICTION,
    PUBLISHED,
    SYNTHETIC,
    UNPUBLISHED,
    PublicClient,
    curated,
    graph,
    literature,
)
from tfcoop.hypotheses import EXPERIMENTS, hypotheses, prioritize
from tfcoop.kinetics import simulate
from tfcoop.models import FACTORS, PAIRS, equilibrium, factorial, fit_binding, fit_rates
from tfcoop.promoter_view import bundled_promoter, show_promoter
from tfcoop.regulator_workspace import (
    regulator_picker,
    show_evidence_graph,
    show_nearest_neighbor,
)
from tfcoop.synthetic import ENERGIES, LOG_K, RATES, benchmark, datasets
from tfcoop.workspace_style import style

st.set_page_config(page_title="TF-Coop", layout="wide")
style()
st.sidebar.markdown(
    '<div class="biotech-brand"><span class="biotech-mark">TF</span>'
    '<div><strong>TF-Coop</strong><small>Regulatory genomics</small></div></div>',
    unsafe_allow_html=True,
)
st.sidebar.button("CXCL8 Promoter", use_container_width=True, on_click=st.session_state.update, kwargs={"analysis_page": None})
page = st.sidebar.radio("Research Tools", [
    "Project Overview", "Scientific Landscape", "Regulatory DNA Viewer", "Regulatory Knowledge Graph",
    "Cooperativity Model", "Regulatory Dynamics", "Hypothesis Comparison",
    "Experiment Prioritization", "Benchmark and Validation",
], index=None, key="analysis_page")
if page is None:
    show_promoter()
    st.stop()

st.title("TF-Coop")
gene = st.sidebar.text_input("Human target gene", CONFIG["gene"]).strip().upper()
factors = [value.strip().upper() for value in st.sidebar.text_input(
    "Candidate regulators (comma separated)", ", ".join(CONFIG["factors"])).split(",") if value.strip()]
disease = st.sidebar.text_input("Disease or tissue context", "HCC")
treatment = st.sidebar.text_input("Treatment or oxygen context", "Baseline")
genotype = st.sidebar.selectbox("CTNNB1 genotype", ["Unspecified", "Wild type", "Mutant"])
beta_activity = st.sidebar.selectbox("β-catenin activity", ["Unmeasured", "Low", "High"])
st.caption(f"{gene} · {disease} · {treatment} · CTNNB1 {genotype} · β-catenin activity {beta_activity}")
st.header(page)
claims = [row for row in curated() if row.target == gene]


def show_json(label, name, payload):
    st.download_button(label, json.dumps(payload, indent=2, ensure_ascii=False), name, "application/json")


def table(rows):
    st.dataframe(rows, use_container_width=True)


def motif_chart(hits):
    data = pd.DataFrame(hits).assign(Orientation=lambda rows: rows["strand"].map({1: "+", -1: "−"}))
    figure = go.Figure()
    for orientation, points in data.groupby("Orientation"):
        figure.add_scatter(x=points["tss_offset"], y=points["matrix"], mode="markers",
                           name=orientation, marker={"symbol": "triangle-right" if orientation == "+" else "triangle-left"},
                           customdata=points[["start", "end", "score"]],
                           hovertemplate="Interval %{customdata[0]}–%{customdata[1]}<br>Score %{customdata[2]:.3f}")
    figure.update_layout(xaxis_title="Position relative to TSS (bp)", yaxis_title="Motif profile")
    figure.add_vline(x=0, line_dash="dot", opacity=0.6)
    st.plotly_chart(figure)
    table(data)


def comparison_chart(observed, predicted):
    figure = go.Figure(go.Scatter(x=observed, y=predicted, mode="markers", name="Observations"))
    bounds = [min(min(observed), min(predicted)), max(max(observed), max(predicted))]
    figure.add_scatter(x=bounds, y=bounds, name="Equality", mode="lines", line={"dash": "dot"})
    figure.update_layout(xaxis_title="Observed expression", yaxis_title="Fitted expression")
    st.plotly_chart(figure)


def network_chart(result):
    regulators = sorted(node for node, data in result.nodes(data=True) if data["kind"] == "regulator")
    targets = sorted(set(result) - set(regulators))
    positions = {name: (0, -i) for i, name in enumerate(regulators)}
    positions.update({name: (1, -(len(regulators) - 1) / 2 - i) for i, name in enumerate(targets)})
    figure = go.Figure()
    for source, target in set(result.edges()):
        x1, y1 = positions[source]
        x2, y2 = positions[target]
        figure.add_annotation(x=x2, y=y2, ax=x1, ay=y1, axref="x", ayref="y",
                              showarrow=True, arrowhead=2, opacity=0.6, standoff=9)
    figure.add_scatter(x=[positions[name][0] for name in positions],
                       y=[positions[name][1] for name in positions],
                       text=list(positions), mode="markers+text", textposition="top center",
                       marker={"size": 14}, hoverinfo="text")
    figure.update_layout(xaxis={"visible": False, "range": [-0.55, 1.55]},
                         yaxis={"visible": False}, height=420, showlegend=False)
    st.plotly_chart(figure)


try:
    if page == "Project Overview":
        st.subheader("Explore CXCL8 regulation")
        st.markdown(
            "Trace published regulatory claims to their source assays, compare models on synthetic data, "
            "and review hypotheses for follow-up experiments."
        )
        for column, title, description, destination in zip(
            st.columns(3),
            ("Published evidence", "Synthetic models", "Proposed experiments"),
            (
                "Inspect curated claims and their assay context.",
                "Compare interaction models on held-out conditions and biological groups.",
                "See which experiments distinguish the competing hypotheses.",
            ),
            ("Scientific Landscape", "Benchmark and Validation", "Experiment Prioritization"),
        ):
            with column:
                st.markdown(f"**{title}**")
                st.write(description)
                st.button(
                    destination,
                    on_click=st.session_state.update,
                    kwargs={"analysis_page": destination},
                )
        st.caption("Uploads are analyzed locally. Public retrieval sends the target and factor symbols only.")
    elif page == "Scientific Landscape":
        st.subheader(PUBLISHED)
        table([asdict(row) for row in claims])
        show_json("Download evidence report", "evidence.json", [asdict(row) for row in claims])
        if st.button("Search public Europe PMC records"):
            if not all(re.fullmatch(r"[A-Z0-9_.-]+", value) for value in [gene, *factors]):
                raise ValueError("Enter standard public gene symbols.")
            with st.spinner("Querying Europe PMC"):
                st.session_state.search = (gene, factors, *literature(PublicClient(), gene, factors))
        if "search" in st.session_state:
            search_gene, search_factors, records, failures = st.session_state.search
            if (search_gene, search_factors) == (gene, factors):
                for factor, rows in records.items():
                    st.subheader(factor)
                    table(rows)
                for problem in failures:
                    st.warning(problem)
    elif page == "Regulatory DNA Viewer":
        mode = st.radio("Reference source", ["Public Ensembl reference", "Synthetic scanner example"])
        if mode == "Synthetic scanner example":
            st.caption(SYNTHETIC)
            st.write("This example uses an invented sequence and two toy profiles to show motif orientation and spacing.")
            _, hits = synthetic_motif_example()
            motif_chart(hits)
            st.stop()
        st.caption(PREDICTION)
        if st.button("Retrieve public transcript annotation"):
            st.session_state.annotation = (gene, transcripts(PublicClient(), gene))
        if st.session_state.get("annotation", (None,))[0] == gene:
            annotation = st.session_state.annotation[1]
            rows = annotation.get("Transcript", [])
            if not rows:
                st.warning("No transcript annotations returned.")
                st.stop()
            ids = [row["id"] for row in rows]
            canonical = annotation.get("canonical_transcript", "").split(".")[0]
            transcript = st.selectbox("Ensembl transcript", ids, index=ids.index(canonical) if canonical in ids else 0)
            upstream = st.number_input("Upstream (bp)", 0, 50000, CONFIG["upstream"])
            downstream = st.number_input("Downstream (bp)", 0, 50000, CONFIG["downstream"])
            matrix_ids = st.text_input("JASPAR matrix IDs", ", ".join(
                CONFIG["matrices"][name] for name in factors if name in CONFIG["matrices"]))
            threshold = st.slider("Relative PWM score threshold", 0.5, 1.0, 0.85)
            scan_key = (gene, transcript, upstream, downstream, matrix_ids, threshold)
            if st.button("Retrieve promoter and scan"):
                matrices = [value.strip() for value in matrix_ids.split(",") if value.strip()]
                if not all(re.fullmatch(r"MA\d+\.\d+", value) for value in matrices):
                    raise ValueError("Use versioned JASPAR matrix IDs.")
                region = promoter(PublicClient(), annotation, transcript, upstream, downstream)
                hits, failures = motifs(PublicClient(), region, matrices, threshold)
                st.session_state.scan = (scan_key, region, hits, failures)
            if st.session_state.get("scan", (None,))[0] == scan_key:
                _, region, hits, failures = st.session_state.scan
                st.write(f"{region.assembly} · {region.transcript} · chr{region.chromosome}:{region.start}–{region.end} · strand {region.strand:+d}")
                st.caption("Scores are relative log odds. Coordinates are 1-based inclusive. Motif matches are candidates for binding.")
                for problem in failures:
                    st.warning(problem)
                if hits:
                    motif_chart(hits)
                else:
                    st.info("No candidate hits returned.")
                uploaded = st.file_uploader("Local occupancy/accessibility intervals CSV", type="csv")
                if uploaded:
                    table(overlaps(region, hits, pd.read_csv(uploaded)))
    elif page == "Regulatory Knowledge Graph":
        if gene == CONFIG["gene"]:
            bundle = bundled_promoter()
            show_evidence_graph(bundle, regulator_picker(bundle))
            st.stop()
        st.caption(PUBLISHED)
        result = graph(claims)
        table([{"from": a, "to": b, **data} for a, b, data in result.edges(data=True)])
        if result.edges:
            network_chart(result)
        st.caption("Curated edges show their source assay context. The case study has no genotype-stratified edge estimates.")
    elif page == "Cooperativity Model":
        functional, binding, _ = datasets()
        choices = ["Nearest-neighbor", "Factorial", "Thermodynamic"] if gene == CONFIG["gene"] else [
            "Factorial", "Thermodynamic"
        ]
        model = st.radio("Model", choices, horizontal=True,
                         help="Nearest-neighbor explores sequence-resolved sites. Thermodynamic fits the "
                              "existing three-factor pairwise model to occupancy data.")
        if model == "Nearest-neighbor":
            bundle = bundled_promoter()
            show_nearest_neighbor(bundle, regulator_picker(bundle))
            st.stop()
        st.caption("Functional interactions quantify departure from the selected null scale. Occupancy data constrain physical binding models.")
        uploaded = st.file_uploader("Local experimental CSV", type="csv")
        st.caption(UNPUBLISHED if uploaded else SYNTHETIC)
        if model == "Factorial":
            frame = pd.read_csv(uploaded) if uploaded else functional
            default = [factor for factor in (factors if uploaded else FACTORS) if factor in frame]
            columns = st.multiselect("Factor columns", [c for c in frame if c not in {"expression", "group"}], default)
            if not columns:
                st.stop()
            scale = st.radio("Null scale", ["linear", "log"])
            degree = int(st.number_input("Highest interaction order", 1, len(columns), min(2, len(columns))))
            ridge = st.number_input("Ridge penalty", 0.0, 1000.0, 0.0)
            groups = frame["group"] if "group" in frame else None
            if groups is not None and groups.isna().any():
                raise ValueError("Provide a biological group ID on every row when using grouped resampling.")
            fit = factorial(frame[columns], frame["expression"], degree, scale, ridge, groups=groups)
            st.caption(PREDICTION)
            results = pd.DataFrame({"term": [" × ".join(columns[i] for i in term) or "Intercept"
                                              for term in fit["terms"]], "coefficient": fit["beta"]})
            for key in ["ci", "bootstrap_ci"]:
                if fit[key] is not None:
                    results[[key + " lower", key + " upper"]] = fit[key]
            table(results)
            st.write(f"Design rank {fit['rank']} · successful bootstrap refits {fit['bootstrap_success']}")
            comparison_chart(frame["expression"], fit["predicted"])
        else:
            frame = pd.read_csv(uploaded) if uploaded else binding
            names = st.text_input("Three complex activity columns", ", ".join(FACTORS))
            columns = [value.strip() for value in names.split(",")]
            if len(set(columns)) != 3 or len(columns) != 3 or "CTNNB1" in [name.upper() for name in columns]:
                raise ValueError("Enter three distinct DNA-binding activity columns. Use TCF/LEF for DNA binding.")
            x = frame[columns].to_numpy()
            occ = [f"occ_{name}" for name in columns]
            if not all(name in frame for name in occ):
                raise ValueError("Expression alone cannot identify binding affinities or interaction energies.")
            independent = fit_binding(x, frame[occ], interactions=False)
            pairwise = fit_binding(x, frame[occ])
            st.caption(PREDICTION)
            for label, fit in [("Independent", independent), ("Pairwise", pairwise)]:
                st.write(label, {key: np.asarray(value).tolist() for key, value in fit.items()})
            if pairwise["locally_identifiable"] and "expression" in frame:
                prob = equilibrium(x, pairwise["parameters"][:3], pairwise["parameters"][3:], np.zeros(8))[0]
                estimated, expression = fit_rates(prob, frame["expression"])
                st.write("Estimated transcription rates by occupancy state", estimated.tolist())
                comparison_chart(frame["expression"], expression)
            if not pairwise["locally_identifiable"]:
                st.warning("The pairwise occupancy fit did not meet the local identifiability criteria.")
            if not uploaded:
                energy = st.slider("RELA–HIF1A interaction energy (kBT)", -4.0, 4.0, float(ENERGIES[0]))
                a = st.slider("HIF1A activity", 0.0, 5.0, 1.0)
                probability, occupancy, expression = equilibrium([[1, a, 1]], LOG_K,
                                                                     [energy, *ENERGIES[1:]], RATES)
                figure = go.Figure(go.Bar(x=[f"{i:03b}" for i in range(8)], y=probability[0]))
                figure.update_layout(xaxis_title="Occupancy state", yaxis_title="Probability")
                st.plotly_chart(figure)
                st.write("Scenario marginal occupancy", occupancy[0].tolist(), "Transcription", float(expression[0]))
    elif page == "Regulatory Dynamics":
        uploaded = st.file_uploader("Local time-course CSV", type="csv")
        frame = pd.read_csv(uploaded) if uploaded else datasets()[2]
        st.caption(UNPUBLISHED if uploaded else SYNTHETIC)
        degradation = st.slider("RNA degradation rate", 0.0, 3.0, 0.6)
        amplitude = st.slider("Transcription amplitude", 0.0, 6.0, 2.0)
        recruitment = st.slider("Effective recruitment rate", 0.01, 3.0, 0.8) if st.checkbox("Use recruitment lag", True) else None
        initial = float(frame["mature_rna"].iloc[0]) if "mature_rna" in frame else 0.0
        prediction = simulate(frame["time"], frame["activity"], amplitude=amplitude, degradation=degradation,
                              recruitment=recruitment, initial=initial)
        st.caption(PREDICTION)
        series = pd.DataFrame({"time": frame["time"], "Predicted mature RNA": prediction["mature_rna"]})
        if "mature_rna" in frame:
            series["Observed mature RNA"] = frame["mature_rna"]
        figure = go.Figure()
        for column in series.columns.drop("time"):
            figure.add_scatter(x=series["time"], y=series[column], mode="lines", name=column)
        figure.update_layout(xaxis_title="Time", yaxis_title="Mature RNA")
        st.plotly_chart(figure)
        st.caption("Recruitment is phenomenological. Microscopic binding and dissociation rates are unestimated.")
        for column, label in [("occupancy", "Observed occupancy"), ("nascent_rna", "Observed nascent RNA"),
                              ("secreted_protein", "Observed secreted protein")]:
            if column in frame:
                st.caption(UNPUBLISHED if uploaded else SYNTHETIC)
                st.line_chart(frame, x="time", y=column, y_label=label)
    elif page in {"Hypothesis Comparison", "Experiment Prioritization"} and gene != CONFIG["gene"]:
        st.info("The bundled biological hypotheses are specific to CXCL8.")
    elif page == "Hypothesis Comparison":
        st.caption(HYPOTHESIS)
        table(hypotheses())
    elif page == "Experiment Prioritization":
        st.caption(HYPOTHESIS)
        selected = st.multiselect("Hypotheses", [row["id"] for row in hypotheses()],
                                  default=[row["id"] for row in hypotheses()])
        cost = st.slider("Cost weight", 0.0, 2.0, 0.25)
        duration = st.slider("Time weight", 0.0, 2.0, 0.15)
        estimates = {}
        with st.expander("Edit ordinal burden estimates"):
            for name, (_, _, baseline_cost, baseline_time) in EXPERIMENTS.items():
                estimates[name] = (st.number_input(f"Cost · {name}", 0, 100, baseline_cost),
                                   st.number_input(f"Time · {name}", 0, 100, baseline_time))
        rows = prioritize(selected, cost, duration, estimates)
        table(rows)
        show_json("Download experiment ranking", "experiments.json", rows)
    else:
        st.caption(SYNTHETIC)
        results = benchmark()
        st.write(f"Seed {results['seed']}. Lower RMSE means better held-out prediction.")
        for column, title, metric in zip(
            st.columns(2),
            ("Expression by held-out biological group", "Occupancy by held-out condition"),
            ("held_out_group_expression_rmse", "held_out_condition_occupancy_rmse"),
        ):
            with column:
                st.subheader(title)
                errors = results[metric]
                labels = [name.replace("_", " ").capitalize() for name in errors]
                figure = go.Figure(go.Bar(x=labels, y=list(errors.values())))
                figure.update_layout(yaxis_title="RMSE")
                st.plotly_chart(figure)
        st.subheader("Recovery of simulated interaction energies")
        table(pd.DataFrame({
            "Regulator pair": [f"{FACTORS[i]} × {FACTORS[j]}" for i, j in PAIRS],
            "Simulated energy (kBT)": results["true_energies"],
            "Estimated energy (kBT)": results["estimated_energies"],
        }))
        st.caption(f"Binding Jacobian rank {results['binding_jacobian_rank']} of 6. HCC predictive accuracy remains unvalidated.")
        st.write("Outside this benchmark · " + ", ".join(results["not_benchmarked"]))
        show_json("Download benchmark results", "benchmark.json", results)
except (ValueError, KeyError, RuntimeError) as exc:
    st.error(str(exc))
