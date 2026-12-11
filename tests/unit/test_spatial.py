"""Unit tests of spatial networks: local models on nodes, linked by hops."""

import numpy as np
import pytest

from cervoise.meanfield import solve_mean_field
from cervoise.models import sir
from cervoise.network import ReactionNetwork
from cervoise.simulation import DirectMethodSimulator
from cervoise.spatial import spatial_network


def dense(vector) -> list[int]:
    """Return a sparse vector as a list of integers."""
    return vector.to_dense().tolist()


def test_one_node_without_hops_is_the_local_network():
    """One SIR node and no hop give the SIR reactions and rates unchanged."""
    local = sir(0.3, 0.1, [990, 10, 0])
    network = spatial_network([local], np.zeros((1, 1)))

    assert network.num_species == 3
    assert len(network.reactions) == 2

    for spatial, original in zip(network.reactions, local.reactions, strict=True):
        assert dense(spatial.reactants) == dense(original.reactants)
        assert dense(spatial.products) == dense(original.products)
        assert spatial.rate == pytest.approx(original.rate, rel=1e-12)


def test_one_node_without_hops_gives_the_same_run():
    """With the same seed, one node and no hop reproduce the non-spatial run."""
    initial = np.array([190, 10, 0])
    times = np.linspace(0.0, 30.0, 31)
    local = sir(0.3, 0.1, initial)
    spatial = spatial_network([local], np.zeros((1, 1)))

    alone = DirectMethodSimulator(local).run(initial, times, np.random.default_rng(3))
    on_graph = DirectMethodSimulator(spatial).run(
        initial, times, np.random.default_rng(3)
    )

    assert np.array_equal(alone.counts, on_graph.counts)


def test_local_reactions_move_to_their_node():
    """Node 1 of two SIR nodes uses positions 3-5 and the rates of its population.

    Node 0 has N = 100 and node 1 has N = 1000, so the infection rate constants are
    beta / N = 3e-3 and 3e-4.
    """
    nodes = [sir(0.3, 0.1, [90, 10, 0]), sir(0.3, 0.1, [990, 10, 0])]
    network = spatial_network(nodes, np.zeros((2, 2)))
    infection_0, recovery_0, infection_1, recovery_1 = network.reactions

    assert network.num_species == 6
    assert dense(infection_0.reactants) == [1, 1, 0, 0, 0, 0]
    assert dense(infection_1.reactants) == [0, 0, 0, 1, 1, 0]
    assert dense(infection_1.products) == [0, 0, 0, 0, 2, 0]
    assert dense(recovery_1.change) == [0, 0, 0, 0, -1, 1]
    assert infection_0.rate == pytest.approx(3e-3, rel=1e-12)
    assert infection_1.rate == pytest.approx(3e-4, rel=1e-12)
    assert recovery_0.rate == pytest.approx(0.1, rel=1e-12)


def test_every_state_hops_along_each_edge():
    """d_01 = 0.5 and d_10 = 0.2 give 3 hops each way, one per SIR state.

    The hops come after the 4 local reactions, from node 0 first.
    """
    nodes = [sir(0.3, 0.1, [90, 10, 0]), sir(0.3, 0.1, [90, 10, 0])]
    network = spatial_network(nodes, np.array([[0.0, 0.5], [0.2, 0.0]]))
    hops = network.reactions[4:]

    assert len(hops) == 6
    assert [hop.rate for hop in hops] == [
        pytest.approx(0.5, rel=1e-12),
        pytest.approx(0.5, rel=1e-12),
        pytest.approx(0.5, rel=1e-12),
        pytest.approx(0.2, rel=1e-12),
        pytest.approx(0.2, rel=1e-12),
        pytest.approx(0.2, rel=1e-12),
    ]

    # infectious of node 0 to infectious of node 1, and back
    assert dense(hops[1].change) == [0, -1, 0, 0, 1, 0]
    assert dense(hops[4].change) == [0, 1, 0, 0, -1, 0]


def test_zero_rate_pairs_have_no_hop():
    """On three nodes, only the edge 0 -> 2 has a hop, for each of the 3 states."""
    nodes = [sir(0.3, 0.1, [90, 10, 0])] * 3
    hopping_rates = np.zeros((3, 3))
    hopping_rates[0, 2] = 0.1
    network = spatial_network(nodes, hopping_rates)

    assert len(network.reactions) == 3 * 2 + 3
    assert dense(network.reactions[-1].change) == [0, 0, -1, 0, 0, 0, 0, 0, 1]


def test_mean_field_of_hopping_relaxes_to_balance():
    r"""One state hopping between 2 nodes with a = 0.3 and b = 0.1, from (50, 0).

    The mean-field counts relax exponentially:
    x_0(t) = N b / (a + b) + N a / (a + b) e^{-(a + b) t}.
    """
    nodes = [ReactionNetwork(1)] * 2
    network = spatial_network(nodes, np.array([[0.0, 0.3], [0.1, 0.0]]))
    times = np.array([0.0, 1.0, 5.0])
    solution = solve_mean_field(network, np.array([50, 0]), times)
    expected = 50.0 * (0.25 + 0.75 * np.exp(-0.4 * times))

    assert solution.counts[:, 0] == pytest.approx(expected, rel=1e-5)
    assert solution.counts[:, 1] == pytest.approx(50.0 - expected, rel=1e-5)


def test_needs_a_node():
    """A graph without nodes is rejected."""
    with pytest.raises(ValueError, match="at least one node"):
        spatial_network([], np.zeros((0, 0)))


def test_local_networks_share_their_number_of_states():
    """An SIR node cannot sit next to a node with one state."""
    with pytest.raises(ValueError, match="same number of states"):
        spatial_network(
            [sir(0.3, 0.1, [90, 10, 0]), ReactionNetwork(1)], np.zeros((2, 2))
        )


@pytest.mark.parametrize(
    ("hopping_rates", "message"),
    [
        (np.zeros((2, 3)), "shape"),
        (np.zeros(2), "shape"),
        (np.array([[0.0, -0.1], [0.1, 0.0]]), "non-negative"),
        (np.array([[0.0, np.inf], [0.1, 0.0]]), "finite"),
        (np.array([[0.0, np.nan], [0.1, 0.0]]), "finite"),
        (np.array([[0.1, 0.1], [0.1, 0.0]]), "diagonal"),
    ],
)
def test_hopping_rates_are_checked(hopping_rates, message):
    """The rates form a square matrix of finite non-negative values, zero diagonal."""
    nodes = [ReactionNetwork(1)] * 2

    with pytest.raises(ValueError, match=message):
        spatial_network(nodes, hopping_rates)
