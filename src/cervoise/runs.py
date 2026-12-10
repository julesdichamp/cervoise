"""Independent runs, one seed per run."""

from collections.abc import Sequence

import numpy as np

from cervoise.outputs import Ensemble
from cervoise.simulation import DirectMethodSimulator


def _checked_seeds(seeds: Sequence[int] | np.ndarray) -> np.ndarray:
    """Check the seeds of an ensemble.

    Args:
        seeds: One seed per run.

    Returns:
        The seeds as a 1-D integer array.

    Raises:
        ValueError: If ``seeds`` is not a non-empty 1-D sequence of distinct
            non-negative integers.
    """
    seeds = np.asarray(seeds)

    if seeds.ndim != 1 or seeds.size == 0:
        raise ValueError(f"seeds must be a non-empty 1-D sequence, got {seeds!r}.")

    if not np.issubdtype(seeds.dtype, np.integer):
        raise ValueError(f"seeds must be integers, got dtype {seeds.dtype}.")

    if np.any(seeds < 0):
        raise ValueError("seeds must be non-negative.")

    # equal seeds would silently give identical runs
    if np.unique(seeds).size != seeds.size:
        raise ValueError("seeds must be distinct.")

    return seeds


def run_ensemble(
    simulator: DirectMethodSimulator,
    initial_counts: np.ndarray,
    times: np.ndarray,
    seeds: Sequence[int] | np.ndarray,
) -> Ensemble:
    """Run independent simulations from the same initial state, one per seed.

    Run ``i`` uses the generator ``numpy.random.default_rng(seeds[i])``, so it is
    the same trajectory as ``simulator.run(initial_counts, times,
    numpy.random.default_rng(seeds[i]))``: any run can be replayed alone, and an
    ensemble can be split into several calls. numpy hashes each seed, so distinct
    seeds, even consecutive ones, give independent streams.

    Args:
        simulator: The simulator to run.
        initial_counts: Counts at ``times[0]``, shared by all runs.
        times: Recording times, shared by all runs.
        seeds: One seed per run: distinct non-negative integers, for example
            ``numpy.arange(100)``.

    Returns:
        The ensemble of recorded runs, with their seeds.

    Raises:
        ValueError: If ``seeds`` is not a non-empty 1-D sequence of distinct
            non-negative integers.
    """
    seeds = _checked_seeds(seeds)

    trajectories = [
        simulator.run(initial_counts, times, np.random.default_rng(seed))
        for seed in seeds
    ]

    return Ensemble.from_trajectories(trajectories, seeds=seeds)
