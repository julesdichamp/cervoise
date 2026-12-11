"""SIR on a hexagon: six regions, all connected together.

Six regions of 1000 people sit on the vertices of a hexagon, and every pair of
regions is linked: each person travels to each other region at rate 0.0005 per day.
The epidemic (R0 = 3) starts with 5 infectious people in region 0 and reaches the
other regions through travellers, a few weeks later. The left panel shows the graph,
the right panel the infectious fraction of every region for one exact run, against
the mean-field ODE of the same network (dashed). In the mean-field limit the five
other regions are identical, so their dashed curves coincide.

Usage: ``python examples/sir_hexagon.py figure.svg`` (or ``.png``, ``.pdf``).
"""

import argparse
from pathlib import Path

import numpy as np
from matplotlib.figure import Figure

from cervoise import (
    DirectMethodSimulator,
    Trajectory,
    solve_mean_field,
    spatial_network,
)
from cervoise.models import I, sir

NUM_REGIONS = 6
REGION_POPULATION = 1000
HOPPING_RATE = 0.0005


def initial_counts() -> np.ndarray:
    """Initial counts of the regions, 5 infectious people in region 0.

    Returns:
        The counts (S, I, R) of every region, shape ``(regions, 3)``.
    """
    counts = np.zeros((NUM_REGIONS, 3), dtype=int)
    counts[:, 0] = REGION_POPULATION
    counts[0] = (REGION_POPULATION - 5, 5, 0)

    return counts


def simulate() -> tuple[Trajectory, Trajectory]:
    """Run one exact simulation and solve the mean-field ODE on the hexagon.

    Returns:
        The exact run and the mean-field solution, on the same time grid, with the
        state of region ``i`` at positions ``3 i`` to ``3 i + 2``.
    """
    counts = initial_counts()

    # one SIR per region, with the rate constants of its own population
    # (R0 = 0.3 / 0.1 = 3), and the same hopping rate between every pair of regions
    local_networks = [sir(0.3, 0.1, region_counts) for region_counts in counts]
    hopping_rates = HOPPING_RATE * (1.0 - np.eye(NUM_REGIONS))
    network = spatial_network(local_networks, hopping_rates)

    # the state vector stacks the regions: (S_0, I_0, R_0, S_1, I_1, R_1, ...)
    initial = counts.ravel()
    times = np.linspace(0.0, 150.0, 301)

    run = DirectMethodSimulator(network).run(initial, times, np.random.default_rng(3))
    mean_field = solve_mean_field(network, initial, times)

    return run, mean_field


def plot(run: Trajectory, mean_field: Trajectory) -> Figure:
    """Plot the graph and the infectious fraction of every region.

    Args:
        run: The exact run.
        mean_field: The mean-field solution on the same time grid.

    Returns:
        The figure.
    """
    figure = Figure(figsize=(11.0, 4.5), layout="tight")
    graph, curves = figure.subplots(1, 2, width_ratios=(1.0, 2.0))
    colors = [f"C{region}" for region in range(NUM_REGIONS)]

    # left: regions on the vertices of a hexagon, every pair linked
    angles = np.pi / 2.0 - 2.0 * np.pi * np.arange(NUM_REGIONS) / NUM_REGIONS
    x_positions, y_positions = np.cos(angles), np.sin(angles)

    for first in range(NUM_REGIONS):
        for second in range(first + 1, NUM_REGIONS):
            graph.plot(
                x_positions[[first, second]],
                y_positions[[first, second]],
                color="0.7",
                lw=1.0,
                zorder=1,
            )

    graph.scatter(x_positions, y_positions, s=600, c=colors, zorder=2)

    for region in range(NUM_REGIONS):
        graph.annotate(
            str(region),
            (x_positions[region], y_positions[region]),
            ha="center",
            va="center",
            color="white",
            weight="bold",
        )

    graph.set_aspect("equal")
    graph.margins(0.15)
    graph.set_axis_off()
    graph.set_title("Six connected regions")

    # right: infectious fraction of every region, exact run and mean-field
    run_counts = run.counts.reshape(len(run.times), NUM_REGIONS, 3)
    mean_field_counts = mean_field.counts.reshape(len(mean_field.times), NUM_REGIONS, 3)

    for region in range(NUM_REGIONS):
        curves.plot(
            run.times,
            run_counts[:, region, I] / REGION_POPULATION,
            color=colors[region],
            lw=1.5,
            label=f"region {region}",
        )
        curves.plot(
            mean_field.times,
            mean_field_counts[:, region, I] / REGION_POPULATION,
            color=colors[region],
            lw=1.0,
            ls="--",
        )

    curves.set_xlabel("time (days)")
    curves.set_ylabel("infectious fraction")
    curves.set_title("One exact run (solid) and the mean-field ODE (dashed)")
    curves.legend()

    return figure


def main() -> None:
    """Simulate, plot and save the figure to the file given on the command line."""
    parser = argparse.ArgumentParser(description="Plot SIR on six connected regions.")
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
