"""Recorded outputs: one trajectory, or an ensemble of runs on a shared time grid."""

from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np


def _read_only(array: np.ndarray) -> np.ndarray:
    """Read-only view of an array.

    The caller keeps write access to the original array; only the view is locked.

    Args:
        array: Any array-like.

    Returns:
        A view of ``array`` that cannot be written to.
    """
    view = np.asarray(array).view()
    view.flags.writeable = False

    return view


@dataclass(frozen=True, eq=False)
class Trajectory:
    r"""Counts of every species on a time grid.

    Column :math:`s` of :attr:`counts` is species :math:`s` of the network, for
    example ``trajectory.counts[:, I]`` with the constants of
    :mod:`cervoise.models`.

    For a stochastic run, the counts recorded at time :math:`t` are the state after
    every event at a time :math:`\le t` (the path is right-continuous). For the
    mean-field ODE they are the solution at :math:`t`.

    The arrays are read-only views and instances compare by identity.

    Attributes:
        times: Recording times, shape ``(times,)``, non-decreasing.
        counts: Counts, shape ``(times, species)``.
    """

    times: np.ndarray
    counts: np.ndarray

    def __post_init__(self) -> None:
        """Check that the shapes are consistent and lock the arrays.

        Raises:
            ValueError: If :attr:`counts` is not of shape ``(times, species)``.
        """
        object.__setattr__(self, "times", _read_only(self.times))
        object.__setattr__(self, "counts", _read_only(self.counts))

        if self.counts.ndim != 2 or self.counts.shape[0] != len(self.times):
            raise ValueError(
                f"counts must have shape ({len(self.times)}, species), got "
                f"{self.counts.shape}."
            )

    @property
    def num_species(self) -> int:
        """Number of species.

        Returns:
            The number of columns of :attr:`counts`.
        """
        return self.counts.shape[1]


@dataclass(frozen=True, eq=False)
class Ensemble:
    """Independent runs recorded on the same time grid.

    For example ``ensemble.counts[:, :, I]`` holds the infectious counts of every run
    at every time.

    The arrays are read-only views and instances compare by identity.

    Attributes:
        times: Recording times, shape ``(times,)``.
        counts: Counts, shape ``(runs, times, species)``.
        seeds: Seed of each run, shape ``(runs,)``, or ``None`` if unknown.
    """

    times: np.ndarray
    counts: np.ndarray
    seeds: np.ndarray | None = None

    def __post_init__(self) -> None:
        """Check that the shapes are consistent and lock the arrays.

        Raises:
            ValueError: If :attr:`counts` is not of shape ``(runs, times, species)``,
                or if :attr:`seeds` is not of shape ``(runs,)``.
        """
        object.__setattr__(self, "times", _read_only(self.times))
        object.__setattr__(self, "counts", _read_only(self.counts))

        if self.counts.ndim != 3 or self.counts.shape[1] != len(self.times):
            raise ValueError(
                f"counts must have shape (runs, {len(self.times)}, species), got "
                f"{self.counts.shape}."
            )

        if self.seeds is not None:
            object.__setattr__(self, "seeds", _read_only(self.seeds))

            if self.seeds.shape != (self.num_runs,):
                raise ValueError(
                    f"seeds must have shape ({self.num_runs},), got {self.seeds.shape}."
                )

    @classmethod
    def from_trajectories(
        cls,
        trajectories: Sequence[Trajectory],
        seeds: np.ndarray | None = None,
    ) -> "Ensemble":
        """Stack trajectories recorded on the same grid.

        Args:
            trajectories: At least one trajectory; all share times and species.
            seeds: Seed of each trajectory, or ``None`` if unknown.

        Returns:
            The ensemble of these runs.

        Raises:
            ValueError: If there is no trajectory, if they do not share the same
                times and number of species, or if there is not one seed per
                trajectory.
        """
        if not trajectories:
            raise ValueError("An ensemble needs at least one trajectory.")

        first = trajectories[0]

        for trajectory in trajectories[1:]:
            if trajectory.num_species != first.num_species or not np.array_equal(
                trajectory.times, first.times
            ):
                raise ValueError("All trajectories must share times and species.")

        return cls(
            times=first.times,
            counts=np.stack([trajectory.counts for trajectory in trajectories]),
            seeds=seeds,
        )

    @property
    def num_runs(self) -> int:
        """Number of runs.

        Returns:
            The size of the first axis of :attr:`counts`.
        """
        return self.counts.shape[0]

    @property
    def num_species(self) -> int:
        """Number of species.

        Returns:
            The size of the last axis of :attr:`counts`.
        """
        return self.counts.shape[2]

    def run(self, index: int) -> Trajectory:
        """One run of the ensemble.

        Args:
            index: Index of the run.

        Returns:
            The trajectory of that run. Its seed, if known, is ``seeds[index]``.
        """
        return Trajectory(times=self.times, counts=self.counts[index])

    def mean(self) -> Trajectory:
        r"""Mean over runs at every recording time.

        .. math::

            \bar{x}_s(t) = \frac{1}{R} \sum_{r=1}^{R} x_s^{(r)}(t)

        Returns:
            A trajectory of floating-point mean counts.
        """
        return Trajectory(times=self.times, counts=self.counts.mean(axis=0))
