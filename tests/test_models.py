import numpy as np
import pytest

from tfcoop.kinetics import simulate
from tfcoop.models import (
    FACTORS,
    STATES,
    equilibrium,
    factorial,
    fit_binding,
    fit_rates,
    nearest_neighbor,
)
from tfcoop.synthetic import ENERGIES, benchmark, datasets


def test_grouped_functional_recovery():
    functional, _, _ = datasets()
    fit = factorial(functional[FACTORS], functional.expression, degree=3,
                    bootstrap=30, groups=functional.group)
    assert fit["rank"] == 8
    index = fit["terms"].index((0, 1))
    assert fit["beta"][index] == pytest.approx(1.4, abs=0.2)
    assert fit["bootstrap_success"] == 30
    assert fit["ci"] is None
    assert fit["bootstrap_ci"].shape == (8, 2)


def test_invalid_factorial_design_and_multiplicative_response():
    with pytest.raises(ValueError, match="rank"):
        factorial([[0, 0], [1, 1]], [1, 2])
    with pytest.raises(ValueError, match="positive"):
        factorial([[0], [1]], [0, 2], degree=1, scale="log")


def test_zero_activity_and_accessibility():
    probability, occupancy, rate = equilibrium([[0, 1, 1]], [0] * 3, [0] * 3, [1] * 8,
                                                accessibility=0.5)
    np.testing.assert_allclose(probability.sum(axis=1), 1)
    assert np.all(probability[0, STATES[:, 0] == 1] == 0)
    np.testing.assert_allclose(occupancy, [[0, 0.25, 0.25]])
    np.testing.assert_allclose(rate, [1])


def test_binding_guard_and_rank():
    with pytest.raises(ValueError, match="Expression alone"):
        fit_binding([[1, 1, 1]])
    assert not fit_binding(np.ones((6, 3)), np.ones((6, 3)) * 0.5)["locally_identifiable"]
    with pytest.raises(ValueError, match="rank"):
        fit_rates(np.ones((10, 8)) / 8, np.ones(10))


def test_synthetic_benchmark_recovers_energies_and_discriminates():
    score = benchmark()
    np.testing.assert_allclose(score["estimated_energies"], ENERGIES, atol=0.08)
    assert score["binding_jacobian_rank"] == 6
    assert score["held_out_group_expression_rmse"]["pairwise"] < score["held_out_group_expression_rmse"]["additive"]
    assert score["held_out_condition_occupancy_rmse"]["pairwise"] < score["held_out_condition_occupancy_rmse"]["independent"]


def test_kinetics_constant_input_matches_analytic_solution():
    time = np.linspace(0, 2, 10)
    result = simulate(time, np.ones(10), baseline=0, amplitude=2, degradation=1,
                      recruitment=0.8)
    np.testing.assert_allclose(result["mature_rna"], 2 * (1 - np.exp(-time)), atol=1e-7)
    with pytest.raises(ValueError, match="increasing"):
        simulate([0, 0], [1, 1])

def test_open_chain_weights_and_fixed_neighbors():
    states, weights, marginal = nearest_neighbor([1, 1, 1], [0, 0, 0], [-np.log(2)] * 2)
    expected = np.array([1, 1, 1, 2, 1, 1, 2, 4]) / 13
    np.testing.assert_allclose(weights, expected)
    np.testing.assert_allclose(marginal, expected @ states)

    states, weights, marginal = nearest_neighbor([1, 0, 1], [0, 0, 0], [-np.log(2)] * 2)
    np.testing.assert_allclose(weights, [0.25, 0.25, 0, 0, 0.25, 0.25, 0, 0])
    np.testing.assert_allclose(marginal, [.5, 0, .5])


def test_nearest_neighbor_single_site_activity_and_binding_energy():
    _, probabilities, marginal = nearest_neighbor([2], [np.log(2)], [])
    np.testing.assert_allclose(probabilities, [.5, .5])
    np.testing.assert_allclose(marginal, [.5])
