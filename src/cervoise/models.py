r"""Ready-made reaction networks and the positions of their species."""

import numpy as np

from cervoise.network import Reaction, ReactionNetwork
from cervoise.rates import rate_constant

# positions of the species in the SIR state vector (S, I, R); I is the standard
# epidemiology name, so the "ambiguous name" lint rule is waived here
S, I, R = 0, 1, 2  # noqa: E741


def sir(
    transmission_rate: float, recovery_rate: float, initial_counts: np.ndarray
) -> ReactionNetwork:
    r"""SIR model: susceptible, infectious, recovered.

    .. math::

        S + I \xrightarrow{\;\beta\;} 2 I, \qquad I \xrightarrow{\;\gamma\;} R

    The state vector is :math:`(S, I, R)`, at the positions given by the module
    constants ``S``, ``I`` and ``R``. The infection has :math:`N^A = (1, 1, 0)` and
    :math:`M^A = (0, 2, 0)`, the recovery :math:`N^A = (0, 1, 0)` and
    :math:`M^A = (0, 0, 1)`.

    The rates are given per head and converted with the population size
    :math:`N = S + I + R` of the initial counts: the infection gets
    :math:`k = \beta / N` and the recovery :math:`k = \gamma`. In the mean-field
    limit, :math:`\dot y_I = \beta y_S y_I - \gamma y_I` and
    :math:`R_0 = \beta / \gamma`. Since :math:`N` is read from the initial counts, the
    rates and the starting state of a simulation cannot disagree.

    Args:
        transmission_rate: Transmission rate :math:`\beta` per head.
        recovery_rate: Recovery rate :math:`\gamma`, the inverse of the mean
            infectious period.
        initial_counts: Initial counts :math:`(S, I, R)`, whose sum is the
            population size :math:`N > 0`.

    Returns:
        The SIR network with 3 species, the infection first and the recovery second.

    Raises:
        ValueError: If ``initial_counts`` does not have 3 entries or sums to 0.
    """
    initial_counts = np.asarray(initial_counts)

    if initial_counts.shape != (3,):
        raise ValueError(
            f"initial_counts must hold the 3 counts (S, I, R), got {initial_counts}."
        )

    population_size = float(initial_counts.sum())

    return ReactionNetwork(
        num_species=3,
        reactions=(
            # infection S + I -> 2I, second order: k = beta / N
            Reaction(
                reactants=[1, 1, 0],
                products=[0, 2, 0],
                rate=rate_constant(transmission_rate, 2, population_size),
            ),
            # recovery I -> R, first order: k = gamma
            Reaction(reactants=[0, 1, 0], products=[0, 0, 1], rate=recovery_rate),
        ),
    )
