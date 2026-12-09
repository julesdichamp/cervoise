r"""Mean-field (large-population) limit of a reaction network."""

import numpy as np
from scipy.integrate import solve_ivp

from cervoise.network import ReactionNetwork
from cervoise.rates import check_population, rate_constants
from cervoise.trajectory import Trajectory


def mean_field_derivative(
    network: ReactionNetwork, population_size: float, counts: np.ndarray
) -> np.ndarray:
    r"""Right-hand side of the mean-field equation, in counts.

    For large counts the falling factorials become powers and the counts follow

    .. math::

        \frac{\mathrm{d} \mathbf{x}}{\mathrm{d} t}
        = \sum_A r^A\, k_A \prod_s x_s^{\,N^A_s}

    (step-by-step document, Section 6). With :math:`k_A = \beta_A N^{1-|N^A|}`, the
    fractions :math:`\mathbf{y} = \mathbf{x}/N` follow the textbook equations, for
    example :math:`\dot y_I = \beta y_S y_I - \gamma y_I` for SIR.

    The mean-field ODE is a reference to validate the exact simulator, not a
    production solver: it is written for readability, with a loop over reactions.

    Args:
        network: The reaction network, with rates per head.
        population_size: Population size :math:`N` of the rate constants.
        counts: Current (real-valued) counts, shape ``(species,)``.

    Returns:
        The time derivative of the counts, shape ``(species,)``.
    """
    derivative = np.zeros(network.num_species)

    for rate_constant, reaction in zip(
        rate_constants(network, population_size), network.reactions, strict=True
    ):
        # mass-action rate of the reaction, with powers instead of falling factorials
        reaction_rate = rate_constant

        for species, order in reaction.reactants:
            reaction_rate *= counts[species] ** order

        # each firing changes the counts by r^A
        for species, change in reaction.change:
            derivative[species] += change * reaction_rate

    return derivative


def solve_mean_field(
    network: ReactionNetwork,
    population_size: float,
    initial_counts: np.ndarray,
    times: np.ndarray,
    relative_tolerance: float = 1e-8,
    absolute_tolerance: float = 1e-8,
) -> Trajectory:
    """Solve the mean-field equation on a time grid.

    Args:
        network: The reaction network, with rates per head.
        population_size: Population size :math:`N` of the rate constants.
        initial_counts: Counts at ``times[0]``, shape ``(species,)``, summing to
            ``population_size``.
        times: Non-decreasing output times; the solution starts at the first one.
        relative_tolerance: Relative tolerance of the ODE solver.
        absolute_tolerance: Absolute tolerance of the ODE solver, in counts.

    Returns:
        The real-valued solution at every time of ``times``.

    Raises:
        ValueError: If the population size is invalid or the initial counts do not
            sum to it.
        RuntimeError: If the ODE solver fails, for example when the solution blows up.
    """
    times = np.asarray(times, dtype=float)
    check_population(initial_counts, population_size)

    solution = solve_ivp(
        lambda _time, counts: mean_field_derivative(network, population_size, counts),
        t_span=(times[0], times[-1]),
        y0=np.asarray(initial_counts, dtype=float),
        # implicit solver: copes with stiff networks (fast stages) and, unlike LSODA,
        # stops with an error instead of hanging when the solution blows up
        method="Radau",
        t_eval=times,
        rtol=relative_tolerance,
        atol=absolute_tolerance,
    )

    if not solution.success:
        raise RuntimeError(f"The mean-field ODE solver failed: {solution.message}")

    return Trajectory(times=times, counts=solution.y.T)
