r"""Rate constants from rates per head, for a population of a given size."""

import math

import numpy as np

from cervoise.network import ReactionNetwork


def _check_population_size(population_size: float) -> None:
    """Check that a population size is positive and finite.

    Args:
        population_size: Population size :math:`N`.

    Raises:
        ValueError: If ``population_size`` is not positive and finite.
    """
    if not math.isfinite(population_size) or population_size <= 0.0:
        raise ValueError(
            f"population_size must be positive and finite, got {population_size}."
        )


def rate_constant(rate_per_head: float, order: int, population_size: float) -> float:
    r"""Rate constant of one group from the rate per head.

    In one well-mixed population of size :math:`N`, a reaction of order
    :math:`n = |N^A|` with rate per head :math:`\beta_A` has the rate constant

    .. math::

        k_A = \beta_A\, N^{\,1 - n}

    (step-by-step document, eq. 7.14 with one region, where
    :math:`f \varrho_0 \Omega = N`). First-order rates are unchanged, an infection
    gets :math:`k_{SI} = \beta / N`, and simulating a smaller population with the same
    :math:`\beta_A` is the down-sampling of Section 7.6.

    Args:
        rate_per_head: Rate per head :math:`\beta_A`.
        order: Order :math:`n` of the reaction.
        population_size: Simulated population size :math:`N > 0`.

    Returns:
        The rate constant :math:`k_A`.

    Raises:
        ValueError: If ``population_size`` is not positive and finite.
    """
    _check_population_size(population_size)

    return rate_per_head * population_size ** (1 - order)


def rate_constants(
    network: ReactionNetwork, population_size: float
) -> tuple[float, ...]:
    r"""Rate constants :math:`k_A` of every reaction of a network.

    Args:
        network: The network, with rates per head.
        population_size: Simulated population size :math:`N > 0`.

    Returns:
        The rate constant of every reaction, in the order of the reactions.

    Raises:
        ValueError: If ``population_size`` is not positive and finite.
    """
    # checked here too, for a network without reactions
    _check_population_size(population_size)

    return tuple(
        rate_constant(reaction.rate, reaction.order, population_size)
        for reaction in network.reactions
    )


def check_population(counts: np.ndarray, population_size: float) -> None:
    r"""Check that counts sum to the population size of the rate constants.

    The rate constants :math:`k_A = \beta_A N^{1 - |N^A|}` assume a population of
    :math:`N` people; starting from another total would silently rescale every
    higher-order rate, for example :math:`R_0`.

    Args:
        counts: Counts of every species, integer or real.
        population_size: Population size :math:`N` of the rate constants.

    Raises:
        ValueError: If the counts do not sum to ``population_size``, up to a relative
            error of :math:`10^{-9}`.
    """
    total = float(np.sum(counts))

    if not math.isclose(total, population_size, rel_tol=1e-9):
        raise ValueError(
            f"The counts sum to {total}, but the rates are for a population of "
            f"{population_size}."
        )
