"""Factorial transcription models and equilibrium promoter occupancy."""
from itertools import combinations, product
from math import comb

import numpy as np
from scipy.optimize import least_squares
from scipy.special import logsumexp
from scipy.stats import t

STATES = np.array(list(product([0, 1], repeat=3)))
PAIRS = tuple(combinations(range(3), 2))
BINDING = np.column_stack([STATES, *[STATES[:, i] * STATES[:, j] for i, j in PAIRS]])
FACTORS = ["RELA", "HIF1A", "JUN"]


def design(x, degree):
    x = np.asarray(x, dtype=float)
    if x.ndim != 2 or not len(x) or not x.shape[1] or not np.isfinite(x).all():
        raise ValueError("Expected a nonempty, finite activity matrix.")
    if not 1 <= degree <= x.shape[1]:
        raise ValueError("Interaction degree must be between one and the number of factors.")
    if sum(comb(x.shape[1], order) for order in range(degree + 1)) > 256:
        raise ValueError("Select fewer factors or a lower interaction degree.")
    terms = [term for order in range(degree + 1)
             for term in combinations(range(x.shape[1]), order)]
    return np.column_stack([x[:, term].prod(axis=1) for term in terms]), terms


def factorial(x, y, degree=2, scale="linear", ridge=0.0, bootstrap=200, seed=42,
              groups=None):
    matrix, terms = design(x, degree)
    y = np.asarray(y, dtype=float)
    if (y.shape != (len(matrix),) or not np.isfinite(y).all()
            or not np.isfinite(ridge) or ridge < 0 or bootstrap < 0):
        raise ValueError("Expected aligned finite responses and nonnegative regularization and bootstrap count.")
    if scale == "log" and np.any(y <= 0):
        raise ValueError("Multiplicative models require positive responses.")
    if scale not in {"linear", "log"}:
        raise ValueError("Choose linear or log scale.")
    observed = np.log(y) if scale == "log" else y
    rank = np.linalg.matrix_rank(matrix)
    penalty = np.diag([0.0] + [np.sqrt(ridge)] * (len(terms) - 1))

    def solve(a, b):
        if ridge:
            a = np.vstack([a, penalty])
            b = np.r_[b, np.zeros(len(terms))]
        return np.linalg.lstsq(a, b, rcond=None)[0]

    if rank < len(terms) and not ridge:
        raise ValueError(f"Factorial terms are not identifiable (rank {rank}/{len(terms)}).")
    beta = solve(matrix, observed)
    estimate = matrix @ beta
    rng = np.random.default_rng(seed)
    if groups is None:
        units = [np.array([i]) for i in range(len(observed))]
    else:
        groups = np.asarray(groups)
        if groups.shape != observed.shape:
            raise ValueError("Expected one biological group per observation.")
        units = [np.flatnonzero(groups == group) for group in np.unique(groups)]
    samples = []
    if len(units) > 1:
        for _ in range(bootstrap):
            rows = np.concatenate([units[i] for i in rng.integers(len(units), size=len(units))])
            if ridge or np.linalg.matrix_rank(matrix[rows]) == len(terms):
                samples.append(solve(matrix[rows], observed[rows]))
    ci = None
    df = len(observed) - len(terms)
    if df > 0 and not ridge and groups is None:
        se = np.sqrt(np.diag(np.linalg.pinv(matrix.T @ matrix)) * np.sum((estimate - observed)**2) / df)
        delta = t.ppf(0.975, df) * se
        ci = np.column_stack([beta - delta, beta + delta])
    return {"terms": terms, "beta": beta, "rank": int(rank), "ci": ci,
            "bootstrap_ci": np.quantile(samples, [0.025, 0.975], axis=0).T if samples else None,
            "bootstrap_success": len(samples), "scale": scale,
            "predicted": np.exp(estimate) if scale == "log" else estimate}


def predict_factorial(x, fit):
    matrix, _ = design(x, max(map(len, fit["terms"])))
    prediction = matrix @ fit["beta"]
    return np.exp(prediction) if fit["scale"] == "log" else prediction


def equilibrium(activities, log_k, energies, rates, triple_energy=0.0, accessibility=1.0):
    activities = np.atleast_2d(np.asarray(activities, dtype=float))
    log_k, energies, rates = map(lambda x: np.asarray(x, dtype=float), (log_k, energies, rates))
    if (activities.shape[1] != 3 or not np.isfinite(activities).all() or (activities < 0).any()
            or log_k.shape != (3,) or energies.shape != (3,) or rates.shape != (8,)
            or not np.isfinite(np.r_[log_k, energies, rates, triple_energy]).all()
            or (rates < 0).any() or not 0 <= accessibility <= 1):
        raise ValueError("Expected three activities, three log affinities, three energies and eight nonnegative rates.")
    # Mask exact zero activity after summing to avoid 0 * -inf.
    log_a = np.log(np.where(activities > 0, activities, 1.0))
    log_w = (log_a + log_k) @ STATES.T - BINDING[:, 3:] @ energies
    log_w -= triple_energy * STATES.prod(axis=1)
    impossible = (activities == 0).astype(int) @ STATES.T > 0
    log_w[impossible] = -np.inf
    probability = np.exp(log_w - logsumexp(log_w, axis=1, keepdims=True)) * accessibility
    probability[:, 0] += 1 - accessibility
    return probability, probability @ STATES, probability @ rates


def fit_binding(activities, occupancy=None, interactions=True, occupancy_sd=1.0):
    if occupancy is None:
        raise ValueError("Expression alone cannot identify binding affinities and interaction energies.")
    occupancy = np.asarray(occupancy, dtype=float)
    activities = np.atleast_2d(np.asarray(activities, dtype=float))
    if (occupancy.shape != activities.shape or not np.isfinite(occupancy).all()
            or (occupancy < 0).any() or (occupancy > 1).any()
            or not np.isfinite(occupancy_sd) or occupancy_sd <= 0):
        raise ValueError("Expected matched occupancy fractions in [0, 1] and a positive noise scale.")
    size = 6 if interactions else 3

    def residual(parameters):
        energies = parameters[3:] if interactions else np.zeros(3)
        marginal = equilibrium(activities, parameters[:3], energies, np.zeros(8))[1]
        return ((marginal - occupancy) / occupancy_sd).ravel()

    fit = least_squares(residual, np.zeros(size), bounds=(-12, 12))
    singular = np.linalg.svd(fit.jac, compute_uv=False)
    rank = int(np.sum(singular > singular[0] * 1e-7)) if len(singular) else 0
    df = occupancy.size - size
    identifiable = rank == size and df > 0 and fit.success and not np.any(fit.active_mask)
    sd = None
    if identifiable:
        sd = np.sqrt(np.diag(np.linalg.pinv(fit.jac.T @ fit.jac)) * np.sum(fit.fun**2) / df)
    return {"parameters": fit.x, "jacobian_rank": rank, "singular_values": singular,
            "standard_errors": sd, "locally_identifiable": bool(identifiable),
            "converged": fit.success, "rmse": float(np.sqrt(np.mean(fit.fun**2)) * occupancy_sd)}


def fit_rates(probabilities, expression):
    from scipy.optimize import nnls

    probabilities = np.asarray(probabilities, dtype=float)
    expression = np.asarray(expression, dtype=float)
    if (probabilities.ndim != 2 or probabilities.shape[1] != 8
            or expression.shape != (len(probabilities),)
            or not np.isfinite(probabilities).all() or not np.isfinite(expression).all()
            or (probabilities < 0).any() or not np.allclose(probabilities.sum(axis=1), 1)
            or (expression < 0).any()):
        raise ValueError("Expected eight state probabilities and aligned nonnegative expression.")
    rank = int(np.linalg.matrix_rank(probabilities))
    if rank < 8:
        raise ValueError(f"State transcription rates are not identifiable (rank {rank}/8).")
    rates, _ = nnls(probabilities, expression)
    return rates, probabilities @ rates


def nearest_neighbor(activities, binding_free_energies, coupling_free_energies):
    """Enumerate binary occupancy on an ordered, open chain.

    Energies are in kBT and activities are relative to a common standard state.
    Set a site's activity to zero to block it while retaining its physical position.
    """
    activities = np.asarray(activities, dtype=float)
    binding = np.asarray(binding_free_energies, dtype=float)
    coupling = np.asarray(coupling_free_energies, dtype=float)
    if (activities.ndim != 1 or not 1 <= len(activities) <= 16
            or binding.shape != activities.shape or coupling.shape != (len(activities) - 1,)
            or not np.isfinite(np.r_[activities, binding, coupling]).all() or (activities < 0).any()):
        raise ValueError("Expected 1–16 ordered sites with matching finite activities and energies.")
    states = np.array(list(product([0, 1], repeat=len(activities))))
    log_activity = np.log(np.where(activities > 0, activities, 1))
    adjacent_occupancy = states[:, :-1] * states[:, 1:]
    log_weight = states @ (log_activity - binding) - adjacent_occupancy @ coupling
    log_weight[np.any(states[:, activities == 0], axis=1)] = -np.inf
    probabilities = np.exp(log_weight - logsumexp(log_weight))
    return states, probabilities, probabilities @ states
