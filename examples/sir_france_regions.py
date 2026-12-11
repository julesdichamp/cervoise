"""SIR on the regions of metropolitan France, linked by land and by air.

The 13 regions of metropolitan France are the nodes of a graph. Two regions are
linked when they share a border or when an air route joins them (Corsica only has
air routes). The data come from release v1.0.0 (INSEE population estimates, 2018
air traffic of the DGAC), in ``examples/data/france_regions.json``.

To run in seconds, every simulated person stands for 1000 inhabitants (about 65 000
people in total). The travel and the initial infections are given in inhabitants and
converted with this scale, so a finer scale mostly changes the fluctuations. At this
coarse scale a link carries one simulated traveller a day, and an imported case can
die out before it starts a local epidemic: on average the other regions peak a few
days later than in the mean-field limit (about 2 days late at 100 inhabitants per
person).

Hopping rates are set simply: every link carries 1000 inhabitants per day in each
direction, so the rate per person from region i to j is 1000 / N_i and the
populations stay balanced. The epidemic (R0 = 3) starts with 10 000 infectious
inhabitants in Grand Est. The example runs 20 exact simulations. The map shows the
mean day each region reaches its epidemic peak; the right panel shows the mean
infectious fraction of every region, with the mean and standard deviation of its
peak day in the legend. The mean curves are flatter than single runs, whose peaks
are spread over several days.

Usage: ``python examples/sir_france_regions.py figure.svg`` (or ``.png``, ``.pdf``).
"""

import argparse
import json
from pathlib import Path

import numpy as np
from matplotlib import colormaps
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
from matplotlib.figure import Figure

from cervoise import DirectMethodSimulator, Ensemble, run_ensemble, spatial_network
from cervoise.models import I, sir

DATA_FILE = Path(__file__).resolve().parent / "data" / "france_regions.json"
INHABITANTS_PER_PERSON = 25
TRAVELLERS_PER_DAY = 1000.0  # inhabitants per day and direction on every link
INITIAL_INFECTIOUS = 10_000  # inhabitants
FIRST_REGION = "Grand Est"
RUNS = 20


def load_regions() -> list[dict]:
    """Read the regions: name, population, centroid, land neighbours, air routes.

    Returns:
        One dictionary per region, in the order of the nodes.
    """
    return json.loads(DATA_FILE.read_text(encoding="utf-8"))


def links(regions: list[dict], kind: str) -> set[tuple[int, int]]:
    """Pairs of linked regions, as node indices ``(i, j)`` with ``i < j``.

    Args:
        regions: The regions.
        kind: ``"land_neighbours"`` or ``"air_routes"``.

    Returns:
        The links of that kind.
    """
    index = {region["name"]: node for node, region in enumerate(regions)}

    return {
        tuple(sorted((node, index[other])))
        for node, region in enumerate(regions)
        for other in region[kind]
    }


def simulate(regions: list[dict]) -> Ensemble:
    """Run exact SIR simulations on the graph of regions, one per seed.

    Args:
        regions: The regions.

    Returns:
        The runs, with the state of region ``i`` at positions ``3 i`` to ``3 i + 2``.
    """
    # one simulated person stands for INHABITANTS_PER_PERSON inhabitants
    populations = np.array(
        [round(region["population"] / INHABITANTS_PER_PERSON) for region in regions]
    )
    counts = np.zeros((len(regions), 3), dtype=int)
    counts[:, 0] = populations

    # the epidemic starts in one region
    first = [region["name"] for region in regions].index(FIRST_REGION)
    infectious = round(INITIAL_INFECTIOUS / INHABITANTS_PER_PERSON)
    counts[first] = (populations[first] - infectious, infectious, 0)

    # the same number of simulated travellers per day both ways on every link, so
    # that N_i d_ij = N_j d_ji and the populations stay balanced
    travellers_per_link = TRAVELLERS_PER_DAY / INHABITANTS_PER_PERSON
    travellers = np.zeros((len(regions), len(regions)))

    for first_node, second_node in links(regions, "land_neighbours") | links(
        regions, "air_routes"
    ):
        travellers[first_node, second_node] = travellers_per_link
        travellers[second_node, first_node] = travellers_per_link

    hopping_rates = travellers / populations[:, np.newaxis]

    # one SIR per region with the rates of its own population (R0 = 0.3 / 0.1 = 3)
    local_networks = [sir(0.3, 0.1, region_counts) for region_counts in counts]
    network = spatial_network(local_networks, hopping_rates)

    times = np.linspace(0.0, 200.0, 201)
    simulator = DirectMethodSimulator(network)

    return run_ensemble(simulator, counts.ravel(), times, np.arange(RUNS))


def plot(regions: list[dict], ensemble: Ensemble) -> Figure:
    """Plot the map coloured by mean peak day and the mean infectious fractions.

    Args:
        regions: The regions.
        ensemble: The exact runs.

    Returns:
        The figure.
    """
    figure = Figure(figsize=(12.0, 5.0), layout="constrained")
    map_axes, curves = figure.subplots(1, 2, width_ratios=(1.0, 1.3))
    times = ensemble.times

    # infectious fraction of every run and region, shape (runs, times, regions)
    counts = ensemble.counts.reshape(ensemble.num_runs, len(times), len(regions), 3)
    populations = counts[0, 0].sum(axis=1)
    infectious_fraction = counts[..., I] / populations

    # day of the peak in every run and region, then its mean and spread per region
    run_peak_days = times[infectious_fraction.argmax(axis=1)]
    peak_days = run_peak_days.mean(axis=0)
    peak_spreads = run_peak_days.std(axis=0)
    norm = Normalize(peak_days.min(), peak_days.max())
    colors = colormaps["viridis"](norm(peak_days))

    # left: regions at their centroids, land links solid and air routes dashed
    longitudes = np.array([region["longitude"] for region in regions])
    latitudes = np.array([region["latitude"] for region in regions])
    land_links = links(regions, "land_neighbours")

    for first_node, second_node in links(regions, "air_routes") - land_links:
        map_axes.plot(
            longitudes[[first_node, second_node]],
            latitudes[[first_node, second_node]],
            color="0.8",
            lw=0.7,
            ls="--",
            zorder=1,
        )

    for first_node, second_node in land_links:
        map_axes.plot(
            longitudes[[first_node, second_node]],
            latitudes[[first_node, second_node]],
            color="0.4",
            lw=1.5,
            zorder=2,
        )

    # node area proportional to the population
    inhabitants = np.array([region["population"] for region in regions])
    map_axes.scatter(
        longitudes,
        latitudes,
        s=inhabitants / inhabitants.max() * 700.0,
        c=colors,
        edgecolors="black",
        zorder=3,
    )

    for region, longitude, latitude in zip(regions, longitudes, latitudes, strict=True):
        map_axes.annotate(
            region["name"],
            (longitude, latitude),
            xytext=(0.0, -16.0),
            textcoords="offset points",
            ha="center",
            fontsize=7,
        )

    # degrees of longitude are shorter than degrees of latitude at 46 N
    map_axes.set_aspect(1.0 / np.cos(np.radians(46.0)))
    map_axes.margins(0.08)
    map_axes.set_axis_off()
    map_axes.set_title("Regions, land links (solid) and air routes (dashed)")
    figure.colorbar(
        ScalarMappable(norm=norm, cmap="viridis"),
        ax=map_axes,
        label="mean day of the epidemic peak",
        shrink=0.7,
    )

    # right: mean infectious fraction over the runs, coloured by mean peak day
    mean_fraction = infectious_fraction.mean(axis=0)

    for node in np.argsort(peak_days):
        curves.plot(
            times,
            mean_fraction[:, node],
            color=colors[node],
            lw=1.2,
            label=(
                f"{regions[node]['name']} "
                f"(day {peak_days[node]:.0f} +/- {peak_spreads[node]:.0f})"
            ),
        )

    curves.set_xlabel("time (days)")
    curves.set_ylabel("mean infectious fraction")
    curves.set_title(
        f"Mean of {ensemble.num_runs} exact runs, started in {FIRST_REGION}"
    )
    curves.legend(fontsize=7, title="region (peak day)", title_fontsize=7)

    return figure


def main() -> None:
    """Simulate, plot and save the figure to the file given on the command line."""
    parser = argparse.ArgumentParser(
        description="Plot SIR on the regions of metropolitan France."
    )
    parser.add_argument(
        "output",
        type=Path,
        help="figure file to write; the format follows the extension (.svg, .png)",
    )
    arguments = parser.parse_args()

    # the folder of the figure may not exist yet
    arguments.output.parent.mkdir(parents=True, exist_ok=True)

    regions = load_regions()
    plot(regions, simulate(regions)).savefig(arguments.output)


if __name__ == "__main__":
    main()
