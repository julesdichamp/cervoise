r"""Integration tests of SIR on several nodes linked by hopping.

Six identical nodes (same population, same initial counts, same rates) are linked
two by two. Each statistical test uses fixed seeds and a tolerance of about 4
standard errors of the estimated quantity.
"""

import numpy as np
import pytest
from scipy.optimize import brentq

from cervoise.models import I, S, sir
from cervoise.runs import run_ensemble
from cervoise.simulation import DirectMethodSimulator
from cervoise.spatial import spatial_network

NUM_NODES = 6
NODE_COUNTS = np.array([490, 10, 0])
NODE_POPULATION = 500


def identical_hexagon(hopping_rate: float) -> DirectMethodSimulator:
    """Return a simulator of six identical SIR nodes (R0 = 3), all pairs linked."""
    local_networks = [sir(0.3, 0.1, NODE_COUNTS)] * NUM_NODES
    hopping_rates = hopping_rate * (1.0 - np.eye(NUM_NODES))

    return DirectMethodSimulator(spatial_network(local_networks, hopping_rates))


def test_isolated_nodes_behave_like_separate_sirs():
    r"""Without hopping, each node is an exact SIR run of its own.

    10 runs of the hexagon give 60 independent node runs, compared with 60 runs of
    one SIR node: the mean number of infectious people at day 20 and of people
    never infected at day 150 agree within 4 standard errors of their difference.
    """
    times = np.array([0.0, 20.0, 150.0])
    hexagon = run_ensemble(
        identical_hexagon(0.0), np.tile(NODE_COUNTS, NUM_NODES), times, np.arange(10)
    )
    single = run_ensemble(
        DirectMethodSimulator(sir(0.3, 0.1, NODE_COUNTS)),
        NODE_COUNTS,
        times,
        np.arange(1000, 1060),
    )

    for time_index, species in ((1, I), (2, S)):
        # one row per node run: (runs, nodes * 3) -> (runs * nodes, 3)
        on_nodes = hexagon.counts[:, time_index].reshape(-1, 3)[:, species]
        alone = single.counts[:, time_index, species]
        standard_error = np.sqrt(
            on_nodes.var(ddof=1) / on_nodes.size + alone.var(ddof=1) / alone.size
        )

        assert on_nodes.mean() == pytest.approx(
            alone.mean(), rel=4.0 * standard_error / alone.mean()
        )


@pytest.mark.parametrize("hopping_rate", [0.0, 0.05])
def test_final_size_does_not_depend_on_hopping(hopping_rate):
    r"""Exact runs of six identical nodes reach the final size of one SIR node.

    From s_0 = 0.98 susceptible and no recovered, the fraction never infected
    solves s = s_0 exp(-R0 (1 - s)) with R0 = 3: s = 0.0581. Hops between identical
    nodes do not change it. The mean over 10 runs is within 4 standard errors of
    it; runs are the independent samples, since hops correlate the nodes of a run.
    Early extinction needs all 10 initial cases of a node to die out, with
    probability (1/3)^10, and plays no role.

    The timing is another matter: without hopping the graph is six independent
    epidemics of 500 people, whose early random phase delays them more than one
    epidemic of 3000 well-mixed people would be.
    """
    initial_susceptible = 0.98
    expected = brentq(
        lambda s: s - initial_susceptible * np.exp(-3.0 * (1.0 - s)), 1e-9, 0.5
    )
    ensemble = run_ensemble(
        identical_hexagon(hopping_rate),
        np.tile(NODE_COUNTS, NUM_NODES),
        np.array([0.0, 150.0]),
        np.arange(10),
    )

    # fraction never infected in the whole graph, one value per run
    final_counts = ensemble.counts[:, -1].reshape(-1, NUM_NODES, 3)
    never_infected = final_counts[:, :, S].sum(axis=1) / (NUM_NODES * NODE_POPULATION)
    standard_error = never_infected.std(ddof=1) / np.sqrt(never_infected.size)

    assert never_infected.mean() == pytest.approx(
        expected, rel=4.0 * standard_error / expected
    )
