"""Unit tests of ensembles of runs."""

import numpy as np
import pytest

from cervoise.ensemble import run_ensemble
from cervoise.models import sir
from cervoise.simulation import DirectMethodSimulator

TIMES = np.linspace(0.0, 30.0, 31)
INITIAL = np.array([190, 10, 0])


def simulator() -> DirectMethodSimulator:
    """Return a simulator of SIR with R0 = 3 in a population of 200."""
    return DirectMethodSimulator(sir(0.3, 0.1, INITIAL))


def test_ensemble_has_one_trajectory_per_run():
    """Five runs give counts of shape (5, times, 3)."""
    ensemble = run_ensemble(simulator(), INITIAL, TIMES, runs=5, seed=1)

    assert ensemble.counts.shape == (5, TIMES.size, 3)
    assert ensemble.num_species == 3


def test_same_seed_gives_same_ensemble():
    """The whole ensemble is reproducible from its seed."""
    first = run_ensemble(simulator(), INITIAL, TIMES, runs=3, seed=11)
    second = run_ensemble(simulator(), INITIAL, TIMES, runs=3, seed=11)

    assert np.array_equal(first.counts, second.counts)


def test_runs_are_not_copies_of_each_other():
    """Runs use different random streams, so they differ."""
    ensemble = run_ensemble(simulator(), INITIAL, TIMES, runs=3, seed=11)

    assert not np.array_equal(ensemble.counts[0], ensemble.counts[1])


def test_each_run_is_reproducible_alone():
    """Run i equals a single run with the i-th spawned seed of the ensemble seed."""
    ensemble = run_ensemble(simulator(), INITIAL, TIMES, runs=3, seed=11)
    third_seed = np.random.SeedSequence(11).spawn(3)[2]
    alone = simulator().run(INITIAL, TIMES, np.random.default_rng(third_seed))

    assert np.array_equal(ensemble.counts[2], alone.counts)


@pytest.mark.parametrize("runs", [0, -1])
def test_runs_must_be_positive(runs):
    """At least one run is needed."""
    with pytest.raises(ValueError, match="runs"):
        run_ensemble(simulator(), INITIAL, TIMES, runs=runs, seed=1)
