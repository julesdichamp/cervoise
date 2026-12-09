"""Independent runs with reproducible random streams."""

import numpy as np

from cervoise.simulation import DirectMethodSimulator
from cervoise.trajectory import Ensemble


def run_ensemble(
    simulator: DirectMethodSimulator,
    initial_counts: np.ndarray,
    times: np.ndarray,
    runs: int,
    seed: int,
) -> Ensemble:
    """Run independent simulations from the same initial state.

    Each run gets its own generator, spawned from one
    :class:`numpy.random.SeedSequence`: the runs are independent, and the whole
    ensemble, as well as each run, is reproducible from ``seed``.

    Args:
        simulator: The simulator to run.
        initial_counts: Counts at ``times[0]``, shared by all runs.
        times: Recording times, shared by all runs.
        runs: Number of runs, at least 1.
        seed: Seed of the ensemble.

    Returns:
        The ensemble of recorded runs.

    Raises:
        ValueError: If ``runs`` is smaller than 1.
    """
    if runs < 1:
        raise ValueError(f"runs must be at least 1, got {runs}.")

    seeds = np.random.SeedSequence(seed).spawn(runs)
    trajectories = [
        simulator.run(initial_counts, times, np.random.default_rng(run_seed))
        for run_seed in seeds
    ]

    return Ensemble.from_trajectories(trajectories)
