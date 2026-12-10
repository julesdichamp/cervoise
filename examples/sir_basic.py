"""Basic SIR: exact stochastic runs against the mean-field ODE.

An SIR epidemic with R0 = 3 in a population of 1000, started by 2 infectious
people. The left panel shows 100 exact runs (Gillespie's direct method), their mean
and the mean-field ODE. The right panel shows the final number of people ever
infected. Most runs end close to the mean-field final size, but about one run in
nine dies out at once: each initial line of infection dies out early with
probability 1/R0, so both do with probability 1/9. These runs, and the random timing
of the others, pull the mean of the runs below the ODE.

Usage: ``python examples/sir_basic.py figure.svg`` (or ``.png``, ``.pdf``).
"""

import argparse
from pathlib import Path

import numpy as np
from matplotlib.figure import Figure

from cervoise import (
    DirectMethodSimulator,
    Ensemble,
    Trajectory,
    run_ensemble,
    solve_mean_field,
)
from cervoise.models import I, S, sir

POPULATION = 1000


def simulate() -> tuple[Ensemble, Trajectory]:
    """Run 100 exact SIR simulations and solve the mean-field ODE.

    Returns:
        The ensemble of runs and the mean-field solution, on the same time grid.
    """
    # rates per head, in days^-1 (R0 = 0.3 / 0.1 = 3); the population size used
    # for the rate constants is the sum of the initial counts
    initial = np.array([POPULATION - 2, 2, 0])  # (S, I, R)
    network = sir(transmission_rate=0.3, recovery_rate=0.1, initial_counts=initial)
    times = np.linspace(0.0, 120.0, 241)

    # 100 exact runs, one per seed (run i replays alone with default_rng(i)), and
    # the mean-field solution
    ensemble = run_ensemble(
        DirectMethodSimulator(network), initial, times, np.arange(100)
    )
    mean_field = solve_mean_field(network, initial, times)

    return ensemble, mean_field


def plot(ensemble: Ensemble, mean_field: Trajectory) -> Figure:
    """Plot the infectious fraction over time and the final size of every run.

    Args:
        ensemble: The exact runs.
        mean_field: The mean-field solution on the same time grid.

    Returns:
        The figure.
    """
    figure = Figure(figsize=(11.0, 4.0), layout="tight")
    curves, histogram = figure.subplots(1, 2)
    times = ensemble.times

    # left: infectious fraction over time, every run, their mean and the ODE; the 100
    # runs are rasterized, which keeps an SVG small (text and axes stay vector)
    for run in range(ensemble.num_runs):
        curves.plot(
            times,
            ensemble.counts[run, :, I] / POPULATION,
            color="0.75",
            lw=0.6,
            rasterized=True,
        )

    curves.plot(
        times,
        ensemble.mean().counts[:, I] / POPULATION,
        color="C0",
        lw=2.0,
        label="mean of runs",
    )
    curves.plot(
        times,
        mean_field.counts[:, I] / POPULATION,
        color="C3",
        lw=2.0,
        ls="--",
        label="mean-field ODE",
    )
    curves.set_xlabel("time (days)")
    curves.set_ylabel("infectious fraction")
    curves.set_title("100 exact runs")
    curves.legend()

    # right: final number of people ever infected, one value per run
    ever_infected = POPULATION - ensemble.counts[:, -1, S]
    mean_field_final = POPULATION - mean_field.counts[-1, S]
    histogram.hist(ever_infected, bins=np.linspace(0, POPULATION, 41), color="C0")
    histogram.axvline(
        mean_field_final, color="C3", ls="--", label="mean-field final size"
    )
    histogram.set_xlabel("people ever infected")
    histogram.set_ylabel("number of runs")
    histogram.set_title("Final size")
    histogram.legend()

    return figure


def main() -> None:
    """Simulate, plot and save the figure to the file given on the command line."""
    parser = argparse.ArgumentParser(
        description="Plot exact SIR runs against the mean-field ODE."
    )
    parser.add_argument(
        "output",
        type=Path,
        help="figure file to write; the format follows the extension (.svg, .png)",
    )
    arguments = parser.parse_args()

    # the folder of the figure may not exist yet
    arguments.output.parent.mkdir(parents=True, exist_ok=True)

    plot(*simulate()).savefig(arguments.output)


if __name__ == "__main__":
    main()
