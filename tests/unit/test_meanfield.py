"""Unit tests of the mean-field equation."""

import numpy as np
import pytest

from cervoise.meanfield import mean_field_derivative, solve_mean_field
from cervoise.models import sir
from cervoise.network import Reaction, ReactionNetwork


def test_sir_derivative():
    """SIR, k = (3e-4, 0.1), x = (900, 100, 0): rates 27 and 10, dx = (-27, 17, 10)."""
    derivative = mean_field_derivative(
        sir(0.3, 0.1), 1000, np.array([900.0, 100.0, 0.0])
    )

    assert derivative.tolist() == pytest.approx([-27.0, 17.0, 10.0], rel=1e-12)


def test_derivative_uses_powers_not_falling_factorials():
    """2A -> B with k = 1 at A = 3: rate 3^2 = 9, not 3 * 2 = 6; dA = -18, dB = 9."""
    network = ReactionNetwork(2, (Reaction([2, 0], [0, 1], 1.0),))
    derivative = mean_field_derivative(network, 1.0, np.array([3.0, 0.0]))

    assert derivative.tolist() == pytest.approx([-18.0, 9.0], rel=1e-12)


def test_decay_solution_is_exponential():
    """A -> B with rate 0.5 from A = 100: A(t) = 100 exp(-0.5 t)."""
    network = ReactionNetwork(2, (Reaction([1, 0], [0, 1], 0.5),))
    times = np.linspace(0.0, 10.0, 11)
    solution = solve_mean_field(network, 100, np.array([100, 0]), times)

    assert solution.counts[:, 0].tolist() == pytest.approx(
        (100.0 * np.exp(-0.5 * times)).tolist(), rel=1e-6
    )


def test_blow_up_raises():
    """2A -> 3A with k = 1 from A = 1 solves A(t) = 1 / (1 - t): it blows up at 1."""
    network = ReactionNetwork(1, (Reaction([2], [3], 1.0),))

    with pytest.raises(RuntimeError, match="failed"):
        solve_mean_field(network, 1.0, np.array([1]), np.array([0.0, 2.0]))


def test_initial_counts_must_sum_to_population_size():
    """Rates for N = 1000 cannot start from 500 people."""
    with pytest.raises(ValueError, match="population of 1000"):
        solve_mean_field(
            sir(0.3, 0.1), 1000, np.array([490, 10, 0]), np.array([0.0, 1.0])
        )
