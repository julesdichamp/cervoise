"""Basic SIR: exact stochastic runs against the mean-field ODE.

An SIR epidemic with R0 = 3 in a population of 1000, started by 2 infectious
people. The left panel shows 100 exact runs (Gillespie's direct method), their mean
and the mean-field ODE. The right panel shows the final number of people ever
infected. Most runs end close to the mean-field final size, but about one run in
nine dies out at once: each initial line of infection dies out early with
probability 1/R0, so both do with probability 1/9. These runs, and the random timing
of the others, pull the mean of the runs below the ODE.
"""

import matplotlib.pyplot as plt
import numpy as np

from cervoise import DirectMethodSimulator, run_ensemble, solve_mean_field
from cervoise.models import I, S, sir

# Model: rates per head, in days^-1 (R0 = 0.3 / 0.1 = 3); the population size
# used for the rate constants is the sum of the initial counts
POPULATION = 1000
initial = np.array([POPULATION - 2, 2, 0])  # (S, I, R)
network = sir(transmission_rate=0.3, recovery_rate=0.1, initial_counts=initial)
times = np.linspace(0.0, 120.0, 241)

# 100 exact runs, reproducible from the seed, and the mean-field solution
ensemble = run_ensemble(
    DirectMethodSimulator(network), initial, times, runs=100, seed=2026
)
mean_field = solve_mean_field(network, initial, times)

figure, (curves, histogram) = plt.subplots(1, 2, figsize=(11.0, 4.0))

# Left: infectious fraction over time
for run in range(ensemble.num_runs):
    curves.plot(times, ensemble.counts[run, :, I] / POPULATION, color="0.75", lw=0.6)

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

# Right: final number of people ever infected, one value per run
ever_infected = POPULATION - ensemble.counts[:, -1, S]
mean_field_final = POPULATION - mean_field.counts[-1, S]
histogram.hist(ever_infected, bins=np.linspace(0, POPULATION, 41), color="C0")
histogram.axvline(mean_field_final, color="C3", ls="--", label="mean-field final size")
histogram.set_xlabel("people ever infected")
histogram.set_ylabel("number of runs")
histogram.set_title("Final size")
histogram.legend()

figure.tight_layout()
plt.show()
