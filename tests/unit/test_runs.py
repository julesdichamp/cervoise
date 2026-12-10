"""Unit tests of independent runs, one seed per run."""

import numpy as np
import pytest

from cervoise.models import sir
from cervoise.runs import run_ensemble
from cervoise.simulation import DirectMethodSimulator

TIMES = np.linspace(0.0, 30.0, 31)
INITIAL = np.array([190, 10, 0])


def simulator() -> DirectMethodSimulator:
    """Return a simulator of SIR with R0 = 3 in a population of 200."""
    return DirectMethodSimulator(sir(0.3, 0.1, INITIAL))


def test_ensemble_has_one_trajectory_per_seed():
    """Five seeds give counts of shape (5, times, 3) and keep the seeds."""
    ensemble = run_ensemble(simulator(), INITIAL, TIMES, seeds=[4, 0, 1, 2, 3])

    assert ensemble.counts.shape == (5, TIMES.size, 3)
    assert ensemble.num_species == 3
    assert ensemble.seeds.tolist() == [4, 0, 1, 2, 3]


def test_each_run_is_a_single_run_with_its_seed():
    """Run i equals simulator.run with default_rng(seeds[i])."""
    seeds = np.array([5, 6, 7])
    ensemble = run_ensemble(simulator(), INITIAL, TIMES, seeds)

    for index, seed in enumerate(seeds):
        alone = simulator().run(INITIAL, TIMES, np.random.default_rng(seed))

        assert np.array_equal(ensemble.counts[index], alone.counts)


def test_split_ensemble_gives_the_same_runs():
    """Seeds [5, 6] then [7] give the same runs as [5, 6, 7] at once."""
    whole = run_ensemble(simulator(), INITIAL, TIMES, [5, 6, 7])
    first_part = run_ensemble(simulator(), INITIAL, TIMES, [5, 6])
    second_part = run_ensemble(simulator(), INITIAL, TIMES, [7])

    assert np.array_equal(whole.counts[:2], first_part.counts)
    assert np.array_equal(whole.counts[2:], second_part.counts)


def test_consecutive_seeds_give_different_runs():
    """Seeds 5, 6 and 7 give different random streams, so different runs."""
    ensemble = run_ensemble(simulator(), INITIAL, TIMES, [5, 6, 7])

    assert not np.array_equal(ensemble.counts[0], ensemble.counts[1])
    assert not np.array_equal(ensemble.counts[1], ensemble.counts[2])


@pytest.mark.parametrize(
    ("seeds", "message"),
    [
        ([], "non-empty"),
        ([[1, 2]], "1-D"),
        ([1.0, 2.0], "integers"),
        ([1, -2], "non-negative"),
        ([3, 1, 3], "distinct"),
    ],
)
def test_seeds_are_checked(seeds, message):
    """Seeds must be a non-empty 1-D sequence of distinct non-negative integers."""
    with pytest.raises(ValueError, match=message):
        run_ensemble(simulator(), INITIAL, TIMES, seeds)
