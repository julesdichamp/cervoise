r"""Exact stochastic simulation with Gillespie's direct method."""

import numpy as np

from cervoise.network import ReactionNetwork
from cervoise.propensity import propensities, propensity
from cervoise.rates import check_population, rate_constants
from cervoise.selection import select_reaction
from cervoise.trajectory import Trajectory


def _checked_times(times: np.ndarray) -> np.ndarray:
    """Validate a recording grid.

    Args:
        times: Recording times.

    Returns:
        The times as a one-dimensional float array.

    Raises:
        ValueError: If the grid is empty, not one-dimensional or decreasing.
    """
    times = np.asarray(times, dtype=float)

    if times.ndim != 1 or times.size == 0:
        raise ValueError("times must be a non-empty one-dimensional array.")

    if np.any(np.diff(times) < 0.0):
        raise ValueError("times must be non-decreasing.")

    return times


def _dependency_graph(network: ReactionNetwork) -> tuple[tuple[int, ...], ...]:
    """Reactions whose propensity can change when each reaction fires.

    Reaction ``d`` depends on reaction ``c`` if ``c`` changes the count of a species
    that is a reactant of ``d``. The graph is built through the species, so its cost
    grows with the number of non-zero entries, not with reactions squared.

    Args:
        network: The reaction network.

    Returns:
        For every reaction, the sorted indices of the reactions it affects.
    """
    # reactions that use each species as a reactant
    users: list[list[int]] = [[] for _ in range(network.num_species)]

    for index, reaction in enumerate(network.reactions):
        for species in reaction.reactants.indices.tolist():
            users[species].append(index)

    # a reaction affects every user of a species it changes
    dependents = []

    for reaction in network.reactions:
        affected: set[int] = set()

        for species in reaction.change.indices.tolist():
            affected.update(users[species])

        dependents.append(tuple(sorted(affected)))

    return tuple(dependents)


class DirectMethodSimulator:
    r"""Exact simulation of a reaction network (Gillespie's direct method).

    From a state :math:`\mathbf{x}` with total propensity
    :math:`a_0(\mathbf{x}) = \sum_A a_A(\mathbf{x})`, one step

    1. waits an exponential time of rate :math:`a_0(\mathbf{x})` (Fact 1 of the
       step-by-step document),
    2. chooses the reaction :math:`A` with probability
       :math:`a_A(\mathbf{x}) / a_0(\mathbf{x})` (Fact 2),
    3. applies its change vector, :math:`\mathbf{x} \leftarrow \mathbf{x} + r^A`.

    The trajectories are exact samples of the chemical master equation. The rate
    constants :math:`k_A = \beta_A N^{1 - |N^A|}` are computed once, and after each
    event only the propensities of the affected reactions are recomputed.

    The simulation advances from one stop time to the next (here, the recording
    times). At a stop, the pending waiting time is discarded and a new one is drawn
    afterwards: since the propensities are constant between events, the exponential
    law is memoryless and the trajectory law is unchanged. Later phases add stops
    where rates change (interventions) or where a run is paused and resumed.

    Attributes:
        network: The reaction network to simulate.
        population_size: Population size :math:`N`; initial counts must sum to it.
    """

    def __init__(self, network: ReactionNetwork, population_size: float) -> None:
        """Prepare the simulation of one network in a population of a given size.

        Args:
            network: The reaction network to simulate, with rates per head.
            population_size: Simulated population size :math:`N > 0`.

        Raises:
            ValueError: If ``population_size`` is not positive and finite.
        """
        self.network = network
        self.population_size = population_size

        # everything the simulation loop reads, prepared once
        self._rate_constants = rate_constants(network, population_size)
        self._reactants = tuple(reaction.reactants for reaction in network.reactions)
        self._changes = tuple(reaction.change for reaction in network.reactions)
        self._dependents = _dependency_graph(network)

    def run(
        self,
        initial_counts: np.ndarray,
        times: np.ndarray,
        rng: np.random.Generator,
    ) -> Trajectory:
        r"""Simulate one trajectory from ``times[0]`` to ``times[-1]``.

        Args:
            initial_counts: Counts at ``times[0]``, shape ``(species,)``,
                non-negative integers summing to the population size.
            times: Non-decreasing recording times; the simulation starts at the
                first one.
            rng: Source of randomness; the run is reproducible for a given state of
                the generator.

        Returns:
            The counts recorded at every time of ``times``: the state after every
            event at a time :math:`\le t`.

        Raises:
            ValueError: If the initial counts or the times are invalid.
        """
        num_species = self.network.num_species
        times = _checked_times(times)
        counts = np.array(initial_counts, dtype=np.int64)

        if counts.shape != (num_species,) or np.any(counts < 0):
            raise ValueError(
                f"initial_counts must be {num_species} non-negative integers, got "
                f"{initial_counts!r}."
            )

        check_population(counts, self.population_size)

        rates = propensities(self._rate_constants, self._reactants, counts)
        recorded = np.empty((times.size, num_species), dtype=np.int64)
        recorded[0] = counts

        # advance from one recording time to the next, recording at each stop
        for index in range(1, times.size):
            self._advance(counts, rates, times[index - 1], times[index], rng)
            recorded[index] = counts

        return Trajectory(times=times, counts=recorded)

    def _advance(
        self,
        counts: np.ndarray,
        rates: np.ndarray,
        start_time: float,
        stop_time: float,
        rng: np.random.Generator,
    ) -> None:
        """Fire every event between two times, updating the state in place.

        Args:
            counts: Current counts, modified in place.
            rates: Current propensities of every reaction, modified in place.
            start_time: Time of the current state.
            stop_time: Time to stop at; events at exactly this time are fired.
            rng: Source of randomness.
        """
        current_time = start_time

        while True:
            total = rates.sum()

            # no reaction can fire: the state is absorbing
            if total <= 0.0:
                return

            # Fact 1: the next event comes after an exponential time of rate a_0
            current_time += rng.exponential(1.0 / total)

            # memoryless: the pending event is dropped, a new wait starts at the stop
            if current_time > stop_time:
                return

            # Fact 2: reaction A fires with probability a_A / a_0
            reaction = select_reaction(rates, rng.random())
            self._fire(reaction, counts, rates)

    def _fire(self, reaction: int, counts: np.ndarray, rates: np.ndarray) -> None:
        r"""Apply one event: change the counts and update the affected propensities.

        This is the only place where the state changes, so per-reaction event counts
        (incidence) and agent bookkeeping will hook in here.

        Args:
            reaction: Index of the reaction that fires.
            counts: Current counts, modified in place.
            rates: Current propensities, modified in place.
        """
        # x <- x + r^A, over the non-zero entries of r^A only
        for species, change in self._changes[reaction]:
            counts[species] += change

        # only reactions with a reactant changed by this event need an update
        for dependent in self._dependents[reaction]:
            rates[dependent] = propensity(
                self._rate_constants[dependent], self._reactants[dependent], counts
            )
