"""Unit tests of rate constants."""

import pytest

from cervoise.rates import rate_constant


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
