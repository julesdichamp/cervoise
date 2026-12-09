"""Unit tests of the direct-method simulator."""

import numpy as np
import pytest

from cervoise.models import R, S, sir
from cervoise.network import Reaction, ReactionNetwork
from cervoise.simulation import DirectMethodSimulator, _dependency_graph

TIMES = np.linspace(0.0, 50.0, 51)


def sir_simulator(population_size: int = 100) -> DirectMethodSimulator:
    """Return a simulator of SIR with R0 = 3 and the given population size."""
    return DirectMethodSimulator(sir(0.3, 0.1), population_size)


def decay_simulator() -> DirectMethodSimulator:
    """Return a simulator of the pure decay A -> B with rate 1, for 5 people."""
    network = ReactionNetwork(2, (Reaction([1, 0], [0, 1], 1.0),))

    return DirectMethodSimulator(network, 5)


def test_first_record_is_the_initial_state():
    """At times[0] no event has happened yet."""
    trajectory = sir_simulator().run(
        np.array([95, 5, 0]), TIMES, np.random.default_rng(1)
    )

    assert trajectory.counts[0].tolist() == [95, 5, 0]
    assert trajectory.times.tolist() == pytest.approx(TIMES.tolist(), rel=1e-12)


def test_absorbing_state_stays_constant():
    """With no infectious person, nothing can happen: every record is the initial."""
    trajectory = sir_simulator().run(
        np.array([100, 0, 0]), TIMES, np.random.default_rng(1)
    )

    assert np.all(trajectory.counts == [100, 0, 0])


def test_decay_ends_with_everything_converted():
    """A -> B from 5 A: after a long time (t = 50, rate 1) every A has become B."""
    trajectory = decay_simulator().run(
        np.array([5, 0]), TIMES, np.random.default_rng(2)
    )

    assert trajectory.counts[-1].tolist() == [0, 5]


def test_decay_counts_change_by_single_steps():
    """Each A -> B event moves one unit: B never decreases and A + B stays 5."""
    times = np.linspace(0.0, 10.0, 1001)
    trajectory = decay_simulator().run(
        np.array([5, 0]), times, np.random.default_rng(3)
    )
    increments = np.diff(trajectory.counts[:, 1])

    assert np.all(increments >= 0)
    assert np.all(trajectory.counts.sum(axis=1) == 5)


def test_sir_conserves_population_and_is_monotone():
    """In SIR, S + I + R is constant, S never increases and R never decreases."""
    trajectory = sir_simulator(1000).run(
        np.array([990, 10, 0]), TIMES, np.random.default_rng(4)
    )

    assert np.all(trajectory.counts.sum(axis=1) == 1000)
    assert np.all(np.diff(trajectory.counts[:, S]) <= 0)
    assert np.all(np.diff(trajectory.counts[:, R]) >= 0)


def test_same_seed_gives_same_trajectory():
    """Two runs with generators seeded identically are identical."""
    simulator = sir_simulator(1000)
    first = simulator.run(np.array([990, 10, 0]), TIMES, np.random.default_rng(7))
    second = simulator.run(np.array([990, 10, 0]), TIMES, np.random.default_rng(7))

    assert np.array_equal(first.counts, second.counts)


def test_different_seeds_give_different_trajectories():
    """Two runs with different seeds differ somewhere."""
    simulator = sir_simulator(1000)
    first = simulator.run(np.array([990, 10, 0]), TIMES, np.random.default_rng(7))
    second = simulator.run(np.array([990, 10, 0]), TIMES, np.random.default_rng(8))

    assert not np.array_equal(first.counts, second.counts)


def test_single_recording_time_returns_initial_state():
    """With times = [0], the only record is the initial state."""
    trajectory = sir_simulator().run(
        np.array([95, 5, 0]), np.array([0.0]), np.random.default_rng(1)
    )

    assert trajectory.counts.tolist() == [[95, 5, 0]]


def test_initial_counts_are_not_modified():
    """The caller's initial array is left unchanged."""
    initial = np.array([95, 5, 0])
    sir_simulator().run(initial, TIMES, np.random.default_rng(1))

    assert initial.tolist() == [95, 5, 0]


@pytest.mark.parametrize("initial", [[95, 5], [95, -5, 0], [[95, 5, 0]]])
def test_invalid_initial_counts_are_rejected(initial):
    """Wrong length, negative counts and wrong shape are rejected."""
    with pytest.raises(ValueError, match="initial_counts"):
        sir_simulator().run(np.array(initial), TIMES, np.random.default_rng(1))


@pytest.mark.parametrize("times", [[], [[0.0, 1.0]], [0.0, 2.0, 1.0]])
def test_invalid_times_are_rejected(times):
    """Empty, two-dimensional and decreasing grids are rejected."""
    with pytest.raises(ValueError, match="times"):
        sir_simulator().run(
            np.array([95, 5, 0]), np.array(times), np.random.default_rng(1)
        )


def test_initial_counts_must_sum_to_population_size():
    """A simulator for N = 100 cannot start from 50 people."""
    with pytest.raises(ValueError, match="population of 100"):
        sir_simulator(100).run(np.array([45, 5, 0]), TIMES, np.random.default_rng(1))


def test_repeated_recording_times_record_the_same_state():
    """With times [0, 1, 1, 2], the two records at t = 1 are equal."""
    trajectory = sir_simulator(1000).run(
        np.array([990, 10, 0]),
        np.array([0.0, 1.0, 1.0, 2.0]),
        np.random.default_rng(5),
    )

    assert trajectory.counts[1].tolist() == trajectory.counts[2].tolist()


def test_fire_applies_change_and_updates_dependent_propensities():
    """SIR, N = 100, x = (90, 10, 0): one infection gives x = (89, 11, 0).

    The propensities become (0.3/100) 89 11 = 2.937 and 0.1 11 = 1.1.
    """
    simulator = sir_simulator(100)
    counts = np.array([90, 10, 0])
    rates = np.array([2.7, 1.0])
    simulator._fire(0, counts, rates)

    assert counts.tolist() == [89, 11, 0]
    assert rates.tolist() == pytest.approx([2.937, 1.1], rel=1e-12)


def test_sir_dependency_graph():
    """Both SIR reactions change I, which both use: each affects both."""
    assert _dependency_graph(sir(0.3, 0.1)) == ((0, 1), (0, 1))


def test_dependency_graph_skips_unaffected_reactions():
    """In A -> B, C -> D, firing A -> B only affects the reaction with reactant A."""
    network = ReactionNetwork(
        4,
        (
            Reaction([1, 0, 0, 0], [0, 1, 0, 0], 1.0),
            Reaction([0, 0, 1, 0], [0, 0, 0, 1], 1.0),
        ),
    )

    assert _dependency_graph(network) == ((0,), (1,))


def test_dependencies_follow_changed_reactants():
    """In S + I -> 2I and R -> S, dependencies follow the changed species.

    R -> S changes R and S, so it affects the infection (reactant S) and itself
    (reactant R). The infection changes S and I, which are not reactants of R -> S,
    so it affects only itself.
    """
    network = ReactionNetwork(
        3,
        (Reaction([1, 1, 0], [0, 2, 0], 1.0), Reaction([0, 0, 1], [1, 0, 0], 1.0)),
    )

    assert _dependency_graph(network) == ((0,), (0, 1))


def test_catalyst_change_affects_nothing():
    """In S + C -> I + C, C does not change: a reaction using only C is unaffected."""
    network = ReactionNetwork(
        3,
        (Reaction([1, 1, 0], [0, 1, 1], 1.0), Reaction([0, 1, 0], [0, 1, 0], 1.0)),
    )

    assert _dependency_graph(network) == ((0,), ())


def test_simulator_rejects_invalid_population_size():
    """The population size is checked when the simulator is created."""
    with pytest.raises(ValueError, match="population_size"):
        DirectMethodSimulator(sir(0.3, 0.1), 0.0)
