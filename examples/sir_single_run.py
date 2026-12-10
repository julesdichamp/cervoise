"""Single SIR run: one exact stochastic trajectory.

The smallest complete use of the library: an SIR epidemic with R0 = 3 in a
population of 1000, started by 5 infectious people, simulated once with Gillespie's
direct method. The counts change by one person at each event, so the curves are
step functions; they are recorded every quarter of a day. The run is reproducible:
the same seed gives the same trajectory.

Usage: ``python examples/sir_single_run.py figure.svg`` (or ``.png``, ``.pdf``).
"""

import argparse
from pathlib import Path

import numpy as np
from matplotlib.figure import Figure

from cervoise import DirectMethodSimulator, Trajectory
from cervoise.models import I, R, S, sir


def simulate() -> Trajectory:
    """Run one exact SIR simulation.

    Returns:
        The counts (S, I, R) recorded every quarter of a day for 120 days.
    """
    # rates per head, in days^-1 (R0 = 0.3 / 0.1 = 3); the population size used
    # for the rate constants is the sum of the initial counts
    initial = np.array([995, 5, 0])  # (S, I, R)
    network = sir(transmission_rate=0.3, recovery_rate=0.1, initial_counts=initial)

    times = np.linspace(0.0, 120.0, 481)
    simulator = DirectMethodSimulator(network)

    return simulator.run(initial, times, np.random.default_rng(seed=1))


def plot(trajectory: Trajectory) -> Figure:
    """Plot the three counts of one run over time.

    Args:
        trajectory: The recorded run.

    Returns:
        The figure.
    """
    figure = Figure(figsize=(7.0, 4.0), layout="tight")
    axes = figure.subplots()

    # the counts hold their value until the next event: plot them as steps
    for species, label in ((S, "susceptible"), (I, "infectious"), (R, "recovered")):
        axes.plot(
            trajectory.times,
            trajectory.counts[:, species],
            drawstyle="steps-post",
            label=label,
        )

    axes.set_xlabel("time (days)")
    axes.set_ylabel("people")
    axes.set_title("One exact SIR run")
    axes.legend()

    return figure


def main() -> None:
    """Simulate, plot and save the figure to the file given on the command line."""
    parser = argparse.ArgumentParser(description="Plot one exact SIR run.")
    parser.add_argument(
        "output",
        type=Path,
        help="figure file to write; the format follows the extension (.svg, .png)",
    )
    arguments = parser.parse_args()

    # the folder of the figure may not exist yet
    arguments.output.parent.mkdir(parents=True, exist_ok=True)

    plot(simulate()).savefig(arguments.output)


if __name__ == "__main__":
    main()
