r"""Choice of the reaction that fires, given the propensities."""

import numpy as np


def select_reaction(propensities: np.ndarray, uniform: float) -> int:
    r"""Reaction chosen by a uniform number, with probability :math:`a_j / a_0`.

    The interval :math:`[0, a_0)` is cut into consecutive pieces of lengths
    :math:`a_1, a_2, \dots`, and the reaction :math:`j` is the one whose piece contains
    :math:`u\, a_0`:

    .. math::

        \sum_{i < j} a_i \;\le\; u\, a_0 \;<\; \sum_{i \le j} a_i .

    A reaction with zero propensity has an empty piece and is never chosen. This is
    Fact 2 of the step-by-step document. The cost is linear in the number of
    reactions; a sum tree will replace it for spatial models.

    Args:
        propensities: Propensities :math:`a_j \ge 0`, with a positive sum
            :math:`a_0`.
        uniform: Uniform number :math:`u \in [0, 1)`.

    Returns:
        Index of the chosen reaction.

    Raises:
        ValueError: If the propensities do not have a positive sum.
    """
    cumulative = np.cumsum(propensities)
    total = cumulative[-1]

    if not total > 0.0:
        raise ValueError(f"The total propensity must be positive, got {total}.")

    reaction = int(np.searchsorted(cumulative, uniform * total, side="right"))

    # rounding can make uniform * total equal to total: fall back on the last reaction
    # with a positive propensity, never on a reaction that cannot fire
    last_possible = int(np.flatnonzero(propensities)[-1])

    return min(reaction, last_possible)
