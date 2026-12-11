"""Unit tests of the mean-field equation."""

import numpy as np
import pytest
from scipy.optimize import brentq

from cervoise.meanfield import mean_field_derivative, solve_mean_field
from cervoise.models import R, sir
from cervoise.network import Reaction, ReactionNetwork


def test_sir_derivative():
    """SIR, k = (3e-4, 0.1), x = (900, 100, 0): rates 27 and 10, dx = (-27, 17, 10)."""
    initial = np.array([900.0, 100.0, 0.0])
    derivative = mean_field_derivative(sir(0.3, 0.1, initial), initial)

    assert derivative.tolist() == pytest.approx([-27.0, 17.0, 10.0], rel=1e-12)


def test_derivative_uses_powers_not_falling_factorials():
    """2A -> B with k = 1 at A = 3: rate 3^2 = 9, not 3 * 2 = 6; dA = -18, dB = 9."""
    network = ReactionNetwork(2, (Reaction([2, 0], [0, 1], 1.0),))
    derivative = mean_field_derivative(network, np.array([3.0, 0.0]))

    assert derivative.tolist() == pytest.approx([-18.0, 9.0], rel=1e-12)


def test_decay_solution_is_exponential():
    """A -> B with rate 0.5 from A = 100: A(t) = 100 exp(-0.5 t)."""
    network = ReactionNetwork(2, (Reaction([1, 0], [0, 1], 0.5),))
    times = np.linspace(0.0, 10.0, 11)
    solution = solve_mean_field(network, np.array([100, 0]), times)

    assert solution.counts[:, 0].tolist() == pytest.approx(
        (100.0 * np.exp(-0.5 * times)).tolist(), rel=1e-6
    )


def test_blow_up_raises():
    """2A -> 3A with k = 1 from A = 1 solves A(t) = 1 / (1 - t): it blows up at 1."""
    network = ReactionNetwork(1, (Reaction([2], [3], 1.0),))

    with pytest.raises(RuntimeError, match="failed"):
        solve_mean_field(network, np.array([1]), np.array([0.0, 2.0]))


def test_sir_final_size_matches_closed_form():
    r"""SIR with R0 = 2.5 from one infectious person in 10^6.

    The mean-field fraction ever infected, R(infinity)/N, solves
    1 - z = exp(-R0 z): z = 0.8926.
    """
    population = 1_000_000
    initial = np.array([population - 1, 1, 0])
    network = sir(0.25, 0.1, initial)
    solution = solve_mean_field(network, initial, np.array([0.0, 2000.0]))
    final_size = brentq(lambda z: 1.0 - z - np.exp(-2.5 * z), 1e-9, 1.0)

    assert solution.counts[-1, R] / population == pytest.approx(final_size, rel=1e-4)
