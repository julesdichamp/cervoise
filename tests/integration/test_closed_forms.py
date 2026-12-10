r"""Integration tests: exact simulations against closed forms of the documents.

Each statistical test uses a fixed seed, so it is deterministic, and a tolerance of
about 4 standard errors of the estimated quantity, so that a correct implementation
passes for essentially every seed.
"""

import numpy as np
import pytest
from scipy.optimize import brentq

from cervoise.meanfield import solve_mean_field
from cervoise.models import I, R, S, sir
from cervoise.network import Reaction, ReactionNetwork
from cervoise.runs import run_ensemble
from cervoise.simulation import DirectMethodSimulator


def sir_final_size(r0: float) -> float:
    r"""Mean-field final fraction ever infected, from a vanishing initial seed.

    It is the positive root :math:`z` of :math:`1 - z = e^{-R_0 z}` (step-by-step
    document, final size of SIR).

    Args:
        r0: Basic reproduction number, larger than 1.

    Returns:
        The final fraction ever infected.
    """
    return brentq(lambda z: 1.0 - z - np.exp(-r0 * z), 1e-9, 1.0)


def test_pure_decay_mean_and_binomial_variance():
    r"""I -> R with rate k = 0.5 from I_0 = 50.

    Each person is still infectious at time t with probability p = exp(-k t),
    independently, so I(t) is binomial: mean I_0 p, variance I_0 p (1 - p).
    """
    network = ReactionNetwork(2, (Reaction([1, 0], [0, 1], 0.5),))
    simulator = DirectMethodSimulator(network)
    times = np.array([0.0, 1.0, 2.0])
    runs = 4000
    ensemble = run_ensemble(simulator, np.array([50, 0]), times, np.arange(runs))
    infectious = ensemble.counts[:, :, 0]

    for time_index, time in enumerate(times[1:], start=1):
        survival = np.exp(-0.5 * time)
        expected_mean = 50.0 * survival
        expected_variance = 50.0 * survival * (1.0 - survival)
        values = infectious[:, time_index]

        # 4 standard errors of the sample mean and of the sample variance
        mean_tolerance = 4.0 * np.sqrt(expected_variance / runs)
        variance_tolerance = 4.0 * expected_variance * np.sqrt(2.0 / (runs - 1))

        assert values.mean() == pytest.approx(expected_mean, abs=mean_tolerance)
        assert values.var(ddof=1) == pytest.approx(
            expected_variance, abs=variance_tolerance
        )


def test_waiting_time_to_first_event_is_exponential():
    r"""SIR with N = 100, S = 90, I = 10, beta = 0.3, gamma = 0.1.

    The total propensity is a_0 = (0.3/100) 90 10 + 0.1 10 = 3.7, so nothing has
    happened by time t with probability exp(-3.7 t) (Fact 1).
    """
    initial = np.array([90, 10, 0])
    simulator = DirectMethodSimulator(sir(0.3, 0.1, initial))
    times = np.array([0.0, 0.1, 0.3])
    runs = 4000
    ensemble = run_ensemble(simulator, initial, times, np.arange(runs))

    for time_index, time in enumerate(times[1:], start=1):
        unchanged = np.all(ensemble.counts[:, time_index] == [90, 10, 0], axis=1)
        expected = np.exp(-3.7 * time)
        tolerance = 4.0 * np.sqrt(expected * (1.0 - expected) / runs)

        assert unchanged.mean() == pytest.approx(expected, abs=tolerance)


def test_first_event_is_an_infection_with_probability_a_si_over_a0():
    r"""Same state as above: the first event is an infection with probability 2.7/3.7.

    Recording at a time much shorter than the mean waiting time 1/3.7, runs with
    exactly one event are those that changed; an infection leaves S = 89 (Fact 2).
    """
    initial = np.array([90, 10, 0])
    simulator = DirectMethodSimulator(sir(0.3, 0.1, initial))
    times = np.array([0.0, 0.002])
    ensemble = run_ensemble(simulator, initial, times, np.arange(40000))
    final = ensemble.counts[:, 1]
    changed = np.any(final != [90, 10, 0], axis=1)
    infections_first = final[changed, 0] == 89
    expected = 2.7 / 3.7
    tolerance = 4.0 * np.sqrt(expected * (1.0 - expected) / changed.sum())

    assert infections_first.mean() == pytest.approx(expected, abs=tolerance)


def test_sir_large_population_follows_mean_field():
    r"""SIR with R0 = 3, N = 10000, I_0 = 100: the fractions follow the ODE.

    Fluctuations of one run are of order 1/sqrt(N) = 0.01 in fraction; the mean of
    20 runs is within 0.01 of the mean-field solution at every time (early
    extinction has probability (1/3)^100 and plays no role).
    """
    population = 10000
    initial = np.array([9900, 100, 0])
    network = sir(0.3, 0.1, initial)
    times = np.linspace(0.0, 100.0, 101)
    ensemble = run_ensemble(
        DirectMethodSimulator(network), initial, times, np.arange(20)
    )
    mean_field = solve_mean_field(network, initial, times)

    for species in (S, I, R):
        simulated = ensemble.mean().counts[:, species] / population
        expected = mean_field.counts[:, species] / population

        assert simulated.tolist() == pytest.approx(expected.tolist(), abs=0.01)


def test_mean_field_final_size_matches_closed_form():
    r"""SIR with R0 = 2.5 from one infectious person in 10^6.

    The mean-field fraction ever infected, R(infinity)/N, solves
    1 - z = exp(-R0 z): z = 0.8926.
    """
    population = 1_000_000
    initial = np.array([population - 1, 1, 0])
    network = sir(0.25, 0.1, initial)
    solution = solve_mean_field(network, initial, np.array([0.0, 2000.0]))

    assert solution.counts[-1, R] / population == pytest.approx(
        sir_final_size(2.5), rel=1e-4
    )


def test_early_extinction_probability_is_one_over_r0():
    r"""SIR with R0 = 2 from one infectious person among N = 1000.

    While susceptibles are not depleted, the epidemic dies out with probability
    1/R0 = 0.5 (step-by-step document, early extinction). A run counts as extinct
    when fewer than 100 people were ever infected: a major outbreak infects about
    800 (final size 0.797), a minor one rarely more than a few tens.
    """
    population = 1000
    initial = np.array([population - 1, 1, 0])
    network = sir(0.2, 0.1, initial)
    runs = 2000
    simulator = DirectMethodSimulator(network)
    ensemble = run_ensemble(
        simulator, initial, np.array([0.0, 1000.0]), np.arange(runs)
    )
    ever_infected = population - ensemble.counts[:, -1, S]
    extinct = ever_infected < 100
    tolerance = 4.0 * np.sqrt(0.25 / runs)

    assert extinct.mean() == pytest.approx(0.5, abs=tolerance)

    # major outbreaks reach the mean-field final size, within finite-size noise
    assert ever_infected[~extinct].mean() / population == pytest.approx(
        sir_final_size(2.0), abs=0.02
    )
