r"""Rate constants from rates per head, for a population of a given size."""

import math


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
    :math:`\beta_A` is the down-sampling of Section 7.6. Model builders such as
    :func:`cervoise.models.sir` use it to give each reaction its rate constant.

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
