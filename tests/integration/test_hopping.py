r"""Integration tests of hopping between nodes, without other reactions.

Every person moves on its own, as a continuous-time random walk on the graph, so the
counts of the nodes have closed forms. Each statistical test uses fixed seeds and a
tolerance of about 4 standard errors of the estimated quantity.
"""

import numpy as np
import pytest
from scipy.special import ive

from cervoise.network import ReactionNetwork
from cervoise.runs import run_ensemble
from cervoise.simulation import DirectMethodSimulator
from cervoise.spatial import spatial_network


def hopping_only(hopping_rates: np.ndarray) -> DirectMethodSimulator:
    """Return a simulator of one state per node that only hops between nodes."""
    num_nodes = len(hopping_rates)

    return DirectMethodSimulator(
        spatial_network([ReactionNetwork(1)] * num_nodes, hopping_rates)
    )


def test_hopping_between_two_nodes_is_binomial():
    r"""One state hopping 0 -> 1 at a = 0.3 and 1 -> 0 at b = 0.1, 50 people at 0.

    Each person moves independently: it is at node 0 at time t with probability
    p = b / (a + b) + a / (a + b) e^{-(a + b) t}, so the count at node 0 is binomial:
    mean 50 p, variance 50 p (1 - p).
    """
    simulator = hopping_only(np.array([[0.0, 0.3], [0.1, 0.0]]))
    times = np.array([0.0, 1.0, 5.0])
    runs = 4000
    ensemble = run_ensemble(simulator, np.array([50, 0]), times, np.arange(runs))
    at_first_node = ensemble.counts[:, :, 0]

    for time_index, time in enumerate(times[1:], start=1):
        probability = 0.25 + 0.75 * np.exp(-0.4 * time)
        expected_mean = 50.0 * probability
        expected_variance = 50.0 * probability * (1.0 - probability)
        values = at_first_node[:, time_index]

        # 4 standard errors of the sample mean and of the sample variance
        mean_tolerance = 4.0 * np.sqrt(expected_variance / runs)
        variance_tolerance = 4.0 * expected_variance * np.sqrt(2.0 / (runs - 1))

        assert values.mean() == pytest.approx(
            expected_mean, rel=mean_tolerance / expected_mean
        )
        assert values.var(ddof=1) == pytest.approx(
            expected_variance, rel=variance_tolerance / expected_variance
        )


def test_hexagon_evens_out_unequal_nodes():
    r"""Six fully connected nodes, rate d = 0.05 per edge, from (24, 0, 48, 12, 0, 36).

    A person starting at node i is at node j at time t with probability
    p_ij = 1/6 + (delta_ij - 1/6) e^{-6 d t}. The count of node j therefore has
    mean N/6 + (x_j(0) - N/6) e^{-6 d t} and variance sum_i x_i(0) p_ij (1 - p_ij).
    At t = 40, e^{-12} is negligible: every node holds N/6 = 20 people on average,
    with the multinomial variance N (1/6) (5/6), whatever its initial count.
    """
    num_nodes, rate = 6, 0.05
    initial = np.array([24, 0, 48, 12, 0, 36])
    population = initial.sum()
    simulator = hopping_only(rate * (1.0 - np.eye(num_nodes)))
    times = np.array([0.0, 2.0, 5.0, 40.0])
    runs = 1000
    ensemble = run_ensemble(simulator, initial, times, np.arange(runs))

    for time_index, time in enumerate(times[1:], start=1):
        decay = np.exp(-num_nodes * rate * time)

        # p[i, j]: probability to be at node j at time t when starting at node i
        probability = 1.0 / num_nodes + (np.eye(num_nodes) - 1.0 / num_nodes) * decay
        expected_mean = (
            population / num_nodes + (initial - population / num_nodes) * decay
        )
        expected_variance = initial @ (probability * (1.0 - probability))
        values = ensemble.counts[:, time_index, :]

        # 4 standard errors of the sample mean and of the sample variance
        mean_tolerance = 4.0 * np.sqrt(expected_variance / runs)
        variance_tolerance = 4.0 * expected_variance * np.sqrt(2.0 / (runs - 1))

        for node in range(num_nodes):
            assert values[:, node].mean() == pytest.approx(
                expected_mean[node], rel=mean_tolerance[node] / expected_mean[node]
            )
            assert values[:, node].var(ddof=1) == pytest.approx(
                expected_variance[node],
                rel=variance_tolerance[node] / expected_variance[node],
            )

    # long after the start, every node holds the same share of the people
    assert expected_mean == pytest.approx(np.full(num_nodes, 20.0), rel=1e-4)


def test_line_spreads_like_diffusion():
    r"""41 nodes on a line, rate D = 1 to each neighbour, 400 people at the centre.

    Far from the ends, each person is a continuous-time random walk: its
    displacement n from the centre at time t has probability e^{-2 D t} I_n(2 D t)
    (modified Bessel function), mean 0 and variance 2 D t, the law of diffusion. Its
    fourth moment is 2 D t + 3 (2 D t)^2. At t = 4 the spread is sqrt(8) = 2.8 nodes,
    so the ends, 20 nodes away, are never reached in practice.
    """
    num_nodes, rate, people = 41, 1.0, 400
    centre = num_nodes // 2

    # hops between neighbours on a line, both ways
    hopping_rates = np.zeros((num_nodes, num_nodes))
    neighbours = np.arange(num_nodes - 1)
    hopping_rates[neighbours, neighbours + 1] = rate
    hopping_rates[neighbours + 1, neighbours] = rate

    initial = np.zeros(num_nodes, dtype=int)
    initial[centre] = people
    times = np.array([0.0, 1.0, 4.0])
    runs = 200
    ensemble = run_ensemble(
        hopping_only(hopping_rates), initial, times, np.arange(runs)
    )
    displacements = np.arange(num_nodes) - centre

    for time_index, time in enumerate(times[1:], start=1):
        counts = ensemble.counts[:, time_index, :]
        spread = 2.0 * rate * time

        # profile: each node is binomial with the Bessel probability
        probability = ive(displacements, spread)
        expected_mean = people * probability
        mean_tolerance = 4.0 * np.sqrt(
            people * probability * (1.0 - probability) / runs
        )

        for node in range(num_nodes):
            assert counts[:, node].mean() == pytest.approx(
                expected_mean[node], rel=mean_tolerance[node] / expected_mean[node]
            )

        # mean squared displacement of all walkers grows like 2 D t
        walkers = runs * people
        squared_displacement = (counts * displacements**2).sum() / walkers
        fourth_moment = spread + 3.0 * spread**2
        tolerance = 4.0 * np.sqrt((fourth_moment - spread**2) / walkers)

        assert squared_displacement == pytest.approx(spread, rel=tolerance / spread)
