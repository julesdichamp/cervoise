"""Unit tests of rate constants and of the population check."""

import numpy as np
import pytest

from cervoise.models import sir
from cervoise.network import ReactionNetwork
from cervoise.rates import check_population, rate_constant, rate_constants


@pytest.mark.parametrize(
    ("order", "expected"),
    [(0, 0.3 * 1000.0), (1, 0.3), (2, 0.3 / 1000.0), (3, 0.3 / 1000.0**2)],
)
def test_rate_constant_is_rate_per_head_times_n_power_one_minus_order(order, expected):
    """Rate constant k = beta N^(1 - n) with beta = 0.3 and N = 1000."""
    assert rate_constant(0.3, order, 1000.0) == pytest.approx(expected, rel=1e-12)


@pytest.mark.parametrize("population_size", [0.0, -5.0, float("inf"), float("nan")])
def test_rate_constant_rejects_invalid_population_size(population_size):
    """The population size must be positive and finite."""
    with pytest.raises(ValueError, match="population_size"):
        rate_constant(0.3, 2, population_size)


def test_rate_constants_of_sir():
    """SIR with beta = 0.3, gamma = 0.1, N = 1000: k = (0.3/1000, 0.1)."""
    assert rate_constants(sir(0.3, 0.1), 1000) == pytest.approx((3e-4, 0.1), rel=1e-12)


def test_rate_constants_check_population_size_without_reactions():
    """The population size is checked even when there is no rate to convert."""
    with pytest.raises(ValueError, match="population_size"):
        rate_constants(ReactionNetwork(1), 0.0)


def test_check_population_accepts_counts_summing_to_n():
    """Counts (990, 10, 0) sum to N = 1000: no error, also for real counts."""
    check_population(np.array([990, 10, 0]), 1000)
    check_population(np.array([989.5, 10.5, 0.0]), 1000)


def test_check_population_rejects_other_totals():
    """Counts summing to 500 with N = 1000 would halve R0: raise ValueError."""
    with pytest.raises(ValueError, match="population of 1000"):
        check_population(np.array([490, 10, 0]), 1000)
