r"""Mass-action propensities with falling factorials."""

from collections.abc import Sequence

import numpy as np

from cervoise.sparse import SparseVector


def falling_factorial(count: int, order: int) -> int:
    r"""Falling factorial :math:`x^{\underline{n}} = x (x - 1) \cdots (x - n + 1)`.

    It is the number of ordered ways to pick ``order`` distinct individuals among
    ``count``. It is 1 for :math:`n = 0` and 0 when :math:`x < n`.

    Args:
        count: Number of individuals :math:`x \ge 0`.
        order: Number of individuals to pick :math:`n \ge 0`.

    Returns:
        The falling factorial :math:`x^{\underline{n}}`.

    Raises:
        ValueError: If ``count`` or ``order`` is negative.
    """
    if count < 0 or order < 0:
        raise ValueError(
            f"count and order must be non-negative, got count={count}, order={order}."
        )

    result = 1

    for offset in range(order):
        result *= count - offset

    return result


def propensity(
    rate_constant: float,
    reactants: SparseVector,
    counts: Sequence[int],
) -> float:
    r"""Mass-action propensity of one reaction.

    .. math::

        a_A(\mathbf{x}) = k_A \prod_s x_s^{\underline{N^A_s}}

    This is the rate of one group times the number of groups (step-by-step
    document, Section 3).

    Args:
        rate_constant: Rate constant :math:`k_A` of the reaction.
        reactants: Reactant vector :math:`N^A` of the reaction.
        counts: Current count of every species.

    Returns:
        The propensity :math:`a_A(\mathbf{x})`.
    """
    result = rate_constant

    # only the species with N^A_s > 0 contribute a factor different from 1
    for species, order in reactants:
        result *= falling_factorial(int(counts[species]), order)

    return float(result)


def propensities(
    rate_constants: Sequence[float],
    reactants: Sequence[SparseVector],
    counts: Sequence[int],
) -> np.ndarray:
    r"""Propensities :math:`a_A(\mathbf{x})` of all reactions.

    Args:
        rate_constants: Rate constant :math:`k_A` of every reaction.
        reactants: Reactant vector :math:`N^A` of every reaction.
        counts: Current count of every species.

    Returns:
        Array of shape ``(number of reactions,)`` with every propensity.
    """
    return np.array(
        [
            propensity(rate_constant, reactant_vector, counts)
            for rate_constant, reactant_vector in zip(
                rate_constants, reactants, strict=True
            )
        ],
        dtype=float,
    )
