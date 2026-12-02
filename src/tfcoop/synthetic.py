"""Deterministic demonstrations and grouped retrospective benchmarks."""
from itertools import product

import numpy as np
import pandas as pd

from tfcoop.kinetics import simulate
from tfcoop.models import (
    FACTORS,
    equilibrium,
    factorial,
    fit_binding,
    predict_factorial,
)

ENERGIES = np.array([-1.1, 0.25, 0.0])
LOG_K = np.array([-0.4, 0.2, -0.15])
RATES = np.array([0.4, 0.7, 0.9, 1.2, 1.9, 2.1, 2.6, 3.7])


def datasets(seed=42):
    rng = np.random.default_rng(seed)
    x = np.tile(np.array(list(product([0, 1], repeat=3))), (12, 1))
    groups = np.repeat(np.arange(12), 8)
    y = (2 + x @ [1.0, 0.7, 0.4] + 1.4 * x[:, 0] * x[:, 1]
         + rng.normal(0, 0.15, 12)[groups] + rng.normal(0, 0.12, len(x)))
    functional = pd.DataFrame(x, columns=FACTORS).assign(expression=y, group=groups)
    activity = np.exp(rng.uniform(-2.5, 2.0, (120, 3)))
    _, occupancy, expression = equilibrium(activity, LOG_K, ENERGIES, RATES)
    binding = pd.DataFrame(activity, columns=FACTORS)
    for index, name in enumerate(FACTORS):
        binding[f"occ_{name}"] = np.clip(occupancy[:, index] + rng.normal(0, 0.008, len(activity)), 0, 1)
    binding["expression"] = expression + rng.normal(0, 0.025, len(activity))
    time = np.linspace(0, 12, 49)
    drive = (1 - np.exp(-time)) * np.exp(-time / 6)
    kinetics = pd.DataFrame({"time": time, "activity": drive,
                             **simulate(time, drive, recruitment=0.8)})
    return functional, binding, kinetics


def benchmark(seed=42):
    functional, binding, _ = datasets(seed)
    train = functional["group"] < 8
    x, y = functional[FACTORS].to_numpy(), functional["expression"].to_numpy()
    scores = {}
    for name, degree, scale, ridge in [
        ("additive", 1, "linear", 0), ("multiplicative", 1, "log", 0),
        ("ridge_main_effects", 1, "linear", 0.2), ("pairwise", 2, "linear", 0),
    ]:
        model = factorial(x[train], y[train], degree, scale, ridge=ridge, bootstrap=0)
        scores[name] = float(np.sqrt(np.mean((predict_factorial(x[~train], model) - y[~train])**2)))
    activity = binding[FACTORS].to_numpy()
    occupancy = binding[[f"occ_{name}" for name in FACTORS]].to_numpy()
    with_pairs = fit_binding(activity[:90], occupancy[:90])
    no_pairs = fit_binding(activity[:90], occupancy[:90], interactions=False)
    test_scores = {}
    for name, fit, energy in [("independent", no_pairs, np.zeros(3)),
                              ("pairwise", with_pairs, with_pairs["parameters"][3:])]:
        prediction = equilibrium(activity[90:], fit["parameters"][:3], energy, np.zeros(8))[1]
        test_scores[name] = float(np.sqrt(np.mean((prediction - occupancy[90:])**2)))
    return {"label": "Synthetic demonstration data", "seed": seed,
            "held_out_group_expression_rmse": scores, "held_out_condition_occupancy_rmse": test_scores,
            "true_energies": ENERGIES.tolist(), "estimated_energies": with_pairs["parameters"][3:].tolist(),
            "binding_jacobian_rank": with_pairs["jacobian_rank"],
            "not_benchmarked": ["Retrieval precision/recall", "Grounding accuracy", "Relationship extraction",
                                "LLM-only baseline", "Experiment ranking effectiveness"]}
