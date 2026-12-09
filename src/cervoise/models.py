r"""Ready-made reaction networks and the positions of their species."""

from cervoise.network import Reaction, ReactionNetwork

# positions of the species in the SIR state vector (S, I, R); I is the standard
# epidemiology name, so the "ambiguous name" lint rule is waived here
S, I, R = 0, 1, 2  # noqa: E741


def sir(transmission_rate: float, recovery_rate: float) -> ReactionNetwork:
    r"""SIR model: susceptible, infectious, recovered.

    .. math::

        S + I \xrightarrow{\;\beta\;} 2 I, \qquad I \xrightarrow{\;\gamma\;} R

    The state vector is :math:`(S, I, R)`, at the positions given by the module
    constants ``S``, ``I`` and ``R``. The infection has :math:`N^A = (1, 1, 0)` and
    :math:`M^A = (0, 2, 0)`, the recovery :math:`N^A = (0, 1, 0)` and
    :math:`M^A = (0, 0, 1)`. Both rates are rates per head
    (:class:`~cervoise.network.Reaction`): in the mean-field limit,
    :math:`\dot y_I = \beta y_S y_I - \gamma y_I` and :math:`R_0 = \beta / \gamma`.

    Args:
        transmission_rate: Transmission rate :math:`\beta` per head.
        recovery_rate: Recovery rate :math:`\gamma`, the inverse of the mean
            infectious period.

    Returns:
        The SIR network with 3 species, the infection first and the recovery second.
    """
    return ReactionNetwork(
        num_species=3,
        reactions=(
            # infection S + I -> 2I
            Reaction(reactants=[1, 1, 0], products=[0, 2, 0], rate=transmission_rate),
            # recovery I -> R
            Reaction(reactants=[0, 1, 0], products=[0, 0, 1], rate=recovery_rate),
        ),
    )
