r"""Spatial networks: local models on the nodes of a graph, linked by hops."""

from collections.abc import Sequence

import numpy as np

from cervoise.network import Reaction, ReactionNetwork
from cervoise.sparse import SparseVector


def _shifted(vector: SparseVector, offset: int, size: int) -> SparseVector:
    """Copy of a vector moved to a larger state vector.

    Args:
        vector: Vector over the states of one node.
        offset: Position of the first state of the node in the larger vector.
        size: Size of the larger vector.

    Returns:
        The vector with entry ``s`` moved to ``offset + s``.
    """
    return SparseVector.from_entries(
        size, {offset + index: value for index, value in vector}
    )


def _check_hopping_rates(hopping_rates: np.ndarray, num_nodes: int) -> np.ndarray:
    """Check a matrix of hopping rates.

    Args:
        hopping_rates: Rate of the hop from node ``i`` to node ``j`` at ``[i, j]``.
        num_nodes: Number of nodes.

    Returns:
        The rates as a float array.

    Raises:
        ValueError: If the matrix is not ``(num_nodes, num_nodes)``, has a negative or
            non-finite entry, or a non-zero diagonal.
    """
    hopping_rates = np.asarray(hopping_rates, dtype=float)

    if hopping_rates.shape != (num_nodes, num_nodes):
        raise ValueError(
            f"hopping_rates must have shape ({num_nodes}, {num_nodes}), got "
            f"{hopping_rates.shape}."
        )

    if not np.all(np.isfinite(hopping_rates)) or np.any(hopping_rates < 0.0):
        raise ValueError("hopping_rates must be finite and non-negative.")

    if np.any(np.diag(hopping_rates) != 0.0):
        raise ValueError("hopping_rates must have a zero diagonal (no hop in place).")

    return hopping_rates


def spatial_network(
    local_networks: Sequence[ReactionNetwork], hopping_rates: np.ndarray
) -> ReactionNetwork:
    r"""Network of local models on the nodes of a graph, linked by hops.

    Node :math:`i` runs its own copy of a local model with :math:`K` states. The
    state vector stacks the nodes: state :math:`s` of node :math:`i` is at position
    :math:`i K + s`, so counts of shape ``(..., nodes * K)`` reshape to
    ``(..., nodes, K)``.

    Each reaction of ``local_networks[i]`` is moved to the positions of node
    :math:`i`, with its rate constant unchanged: the local networks carry the rates of
    their own node (for example ``sir(beta, gamma, counts_of_node)``, whose infection
    uses the population of that node). Every state moves along the edges of the graph
    with a first-order hop

    .. math::

        X_{i, s} \xrightarrow{\;d_{ij}\;} X_{j, s},

    where :math:`d_{ij}` is the rate per person of the hop from :math:`i` to
    :math:`j`. A hop is a reaction like the others: the simulators do not know about
    space. Pairs with :math:`d_{ij} = 0` have no hop.

    Mobility conserves the mean population of every node when the flows balance,
    :math:`N_i d_{ij} = N_j d_{ji}`, for example :math:`d_{ij} = F_{ij} / N_i` with
    :math:`F_{ij} = F_{ji}` travellers per unit time in each direction.

    Args:
        local_networks: One local network per node, all with the same number of
            states :math:`K`.
        hopping_rates: Matrix of shape ``(nodes, nodes)`` with :math:`d_{ij}` at
            ``[i, j]``: finite, non-negative, with a zero diagonal.

    Returns:
        The network over ``nodes * K`` species: the local reactions node by node,
        then the hops ordered by source node, target node and state.

    Raises:
        ValueError: If there is no node, if the local networks differ in their
            number of states, or if ``hopping_rates`` is invalid.
    """
    if not local_networks:
        raise ValueError("A spatial network needs at least one node.")

    num_states = local_networks[0].num_species

    if any(network.num_species != num_states for network in local_networks):
        raise ValueError("All local networks must have the same number of states.")

    num_nodes = len(local_networks)
    hopping_rates = _check_hopping_rates(hopping_rates, num_nodes)
    size = num_nodes * num_states
    reactions = []

    # local reactions of node i, moved to positions i * K + s
    for node, network in enumerate(local_networks):
        offset = node * num_states

        for reaction in network.reactions:
            reactions.append(
                Reaction(
                    reactants=_shifted(reaction.reactants, offset, size),
                    products=_shifted(reaction.products, offset, size),
                    rate=reaction.rate,
                )
            )

    # hops X_(i, s) -> X_(j, s), one per edge and state
    for source, target in zip(*np.nonzero(hopping_rates), strict=True):
        for state in range(num_states):
            reactions.append(
                Reaction(
                    reactants=SparseVector.from_entries(
                        size, {int(source) * num_states + state: 1}
                    ),
                    products=SparseVector.from_entries(
                        size, {int(target) * num_states + state: 1}
                    ),
                    rate=float(hopping_rates[source, target]),
                )
            )

    return ReactionNetwork(num_species=size, reactions=reactions)
