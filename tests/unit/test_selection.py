"""Unit tests of the reaction selection."""

import numpy as np
import pytest

from cervoise.selection import select_reaction


@pytest.mark.parametrize(
    ("uniform", "expected"),
    [(0.0, 0), (0.24, 0), (0.25, 2), (0.99, 2)],
)
def test_reaction_is_the_piece_containing_u_times_total(uniform, expected):
    """Propensities (1, 0, 3): pieces [0, 1), empty, [1, 4) of a total of 4.

    u * 4 = 0.96 falls in the first piece; u * 4 = 1.0 in the third one; the reaction
    with zero propensity is skipped.
    """
    assert select_reaction(np.array([1.0, 0.0, 3.0]), uniform) == expected


def test_rounding_at_the_top_never_selects_an_impossible_reaction():
    """With u * total equal to total, the last reaction with a positive propensity."""
    assert select_reaction(np.array([1.0, 2.0, 0.0]), 1.0) == 1


def test_zero_total_is_rejected():
    """Nothing can be selected when every propensity is zero."""
    with pytest.raises(ValueError, match="positive"):
        select_reaction(np.array([0.0, 0.0]), 0.5)
