"""Unit tests of falling factorials and mass-action propensities."""

import pytest

from cervoise.propensity import falling_factorial, propensities, propensity
from cervoise.sparse import SparseVector


@pytest.mark.parametrize(
    ("count", "order", "expected"),
    [(5, 0, 1), (5, 1, 5), (5, 2, 20), (5, 3, 60), (2, 3, 0), (0, 0, 1), (0, 1, 0)],
)
def test_falling_factorial_values(count, order, expected):
    """x(x-1)...(x-n+1): 5*4 = 20, 5*4*3 = 60, and 0 when x < n."""
    assert falling_factorial(count, order) == expected


@pytest.mark.parametrize(("count", "order"), [(-1, 1), (1, -1)])
def test_falling_factorial_rejects_negative_arguments(count, order):
    """Negative counts or orders are invalid."""
    with pytest.raises(ValueError, match="non-negative"):
        falling_factorial(count, order)


def test_infection_propensity_is_k_times_s_times_i():
    """S + I -> 2I with k = 0.5, S = 10, I = 3 gives 0.5 * 10 * 3 = 15."""
    reactants = SparseVector.from_dense([1, 1, 0])

    assert propensity(0.5, reactants, [10, 3, 0]) == pytest.approx(15.0, rel=1e-12)


def test_repeated_reactant_uses_falling_factorial():
    """S + 2I -> 3I with k = 1, S = 4, I = 3 gives 4 * 3 * 2 = 24, not 4 * 9."""
    reactants = SparseVector.from_dense([1, 2])

    assert propensity(1.0, reactants, [4, 3]) == pytest.approx(24.0, rel=1e-12)


def test_propensity_is_zero_when_a_reactant_is_missing():
    """With no infectious person, infection cannot fire."""
    assert propensity(0.5, SparseVector.from_dense([1, 1]), [10, 0]) == pytest.approx(
        0.0, abs=0.0
    )


def test_order_zero_propensity_is_the_rate_constant():
    """A source reaction has propensity k, whatever the counts."""
    assert propensity(2.5, SparseVector.from_dense([0]), [7]) == pytest.approx(
        2.5, rel=1e-12
    )


def test_propensities_of_all_reactions():
    """SIR with k_SI = 0.01, k_IR = 0.1, S = 90, I = 10: [9.0, 1.0]."""
    reactants = [
        SparseVector.from_dense([1, 1, 0]),
        SparseVector.from_dense([0, 1, 0]),
    ]
    result = propensities([0.01, 0.1], reactants, [90, 10, 0])

    assert result.tolist() == pytest.approx([9.0, 1.0], rel=1e-12)
