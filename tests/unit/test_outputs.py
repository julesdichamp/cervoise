"""Unit tests of recorded trajectories and ensembles."""

import numpy as np
import pytest

from cervoise.outputs import Ensemble, Trajectory

TIMES = np.array([0.0, 1.0])


def make_trajectory(scale: int) -> Trajectory:
    """Return a trajectory with counts [[1, 2], [3, 4]] times ``scale``."""
    return Trajectory(TIMES, scale * np.array([[1, 2], [3, 4]]))


def test_trajectory_has_one_column_per_species():
    """Counts [[1, 2], [3, 4]] have 2 species; species 1 over time is [2, 4]."""
    trajectory = make_trajectory(1)

    assert trajectory.num_species == 2
    assert trajectory.counts[:, 1].tolist() == [2, 4]


@pytest.mark.parametrize("shape", [(3, 2), (2,), (2, 2, 1)])
def test_trajectory_shape_is_checked(shape):
    """Counts must be two-dimensional, with one row per time."""
    with pytest.raises(ValueError, match="shape"):
        Trajectory(TIMES, np.zeros(shape))


def test_ensemble_from_trajectories_stacks_runs():
    """Two runs give counts of shape (2, 2, 2); species 1 of each run over time."""
    ensemble = Ensemble.from_trajectories([make_trajectory(1), make_trajectory(2)])

    assert ensemble.num_runs == 2
    assert ensemble.num_species == 2
    assert ensemble.counts.shape == (2, 2, 2)
    assert ensemble.counts[:, :, 1].tolist() == [[2, 4], [4, 8]]
    assert ensemble.run(1).counts[:, 0].tolist() == [2, 6]


def test_ensemble_mean_averages_runs():
    """The mean of runs scaled by 1 and 2 is 1.5 times the base counts."""
    ensemble = Ensemble.from_trajectories([make_trajectory(1), make_trajectory(2)])
    mean = ensemble.mean()

    assert mean.counts.tolist() == [
        pytest.approx([1.5, 3.0], rel=1e-12),
        pytest.approx([4.5, 6.0], rel=1e-12),
    ]


def test_ensemble_needs_trajectories():
    """An empty list of trajectories is rejected."""
    with pytest.raises(ValueError, match="at least one"):
        Ensemble.from_trajectories([])


def test_ensemble_rejects_different_grids():
    """Trajectories on different time grids cannot be stacked."""
    other = Trajectory(np.array([0.0, 2.0]), np.zeros((2, 2)))

    with pytest.raises(ValueError, match="share"):
        Ensemble.from_trajectories([make_trajectory(1), other])


def test_ensemble_rejects_different_numbers_of_species():
    """A trajectory of 3 species cannot be stacked with one of 2."""
    other = Trajectory(TIMES, np.zeros((2, 3)))

    with pytest.raises(ValueError, match="share"):
        Ensemble.from_trajectories([make_trajectory(1), other])


@pytest.mark.parametrize("shape", [(2, 2), (1, 3, 2)])
def test_ensemble_shape_is_checked(shape):
    """Counts must have shape (runs, times, species)."""
    with pytest.raises(ValueError, match="shape"):
        Ensemble(TIMES, np.zeros(shape))


def test_trajectory_arrays_are_read_only_views():
    """Writing into a trajectory fails, but the caller's array stays writable."""
    counts = np.array([[1, 2], [3, 4]])
    trajectory = Trajectory(TIMES, counts)

    with pytest.raises(ValueError, match="read-only"):
        trajectory.counts[0, 0] = 7

    counts[0, 0] = 7

    assert trajectory.counts[0, 0] == 7


def test_ensemble_arrays_are_read_only():
    """Writing into an ensemble fails."""
    ensemble = Ensemble.from_trajectories([make_trajectory(1), make_trajectory(2)])

    with pytest.raises(ValueError, match="read-only"):
        ensemble.counts[0, 0, 0] = 7


def test_trajectories_compare_by_identity():
    """Equal contents do not make two trajectories equal, and comparing never fails."""
    first = make_trajectory(1)

    assert first == first
    assert first != make_trajectory(1)


def test_ensemble_seeds_default_to_unknown():
    """Without seeds, the seed of each run is unknown."""
    ensemble = Ensemble.from_trajectories([make_trajectory(1), make_trajectory(2)])

    assert ensemble.seeds is None


def test_ensemble_keeps_one_seed_per_run():
    """Seeds [7, 3] are stored in run order, read-only."""
    ensemble = Ensemble.from_trajectories(
        [make_trajectory(1), make_trajectory(2)], seeds=np.array([7, 3])
    )

    assert ensemble.seeds.tolist() == [7, 3]
    assert not ensemble.seeds.flags.writeable


@pytest.mark.parametrize("seeds", [[7], [7, 3, 5], [[7, 3]]])
def test_ensemble_needs_one_seed_per_run(seeds):
    """Two runs need exactly two seeds, in a 1-D array."""
    with pytest.raises(ValueError, match="seeds"):
        Ensemble(TIMES, np.zeros((2, 2, 2)), seeds=np.array(seeds))
