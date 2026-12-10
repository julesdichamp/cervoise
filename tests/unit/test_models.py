"""Unit tests of the ready-made networks."""

import numpy as np
import pytest

from cervoise.models import I, R, S, sir


def test_sir_species_and_reactions():
    """SIR has 3 species, an infection S + I -> 2I and a recovery I -> R."""
    network = sir(0.3, 0.1, [990, 10, 0])
    infection, recovery = network.reactions

    assert network.num_species == 3
    assert infection.reactants.to_dense().tolist() == [1, 1, 0]
    assert infection.products.to_dense().tolist() == [0, 2, 0]
    assert recovery.reactants.to_dense().tolist() == [0, 1, 0]
    assert recovery.products.to_dense().tolist() == [0, 0, 1]


def test_sir_rate_constants_use_population_of_initial_counts():
    """With (990, 10, 0), N = 1000: beta = 0.3, gamma = 0.1 give k = (3e-4, 0.1)."""
    infection, recovery = sir(0.3, 0.1, np.array([990, 10, 0])).reactions

    assert infection.rate == pytest.approx(3e-4, rel=1e-12)
    assert recovery.rate == pytest.approx(0.1, rel=1e-12)


@pytest.mark.parametrize("initial_counts", [[990, 10], [[990, 10, 0]]])
def test_sir_needs_three_initial_counts(initial_counts):
    """The initial state of SIR has exactly 3 counts."""
    with pytest.raises(ValueError, match="3 counts"):
        sir(0.3, 0.1, initial_counts)


def test_sir_needs_a_positive_population():
    """With nobody in the population, the rate constants are undefined."""
    with pytest.raises(ValueError, match="population_size"):
        sir(0.3, 0.1, [0, 0, 0])


def test_sir_positions():
    """S, I and R are the positions 0, 1 and 2 of the state vector."""
    assert (S, I, R) == (0, 1, 2)
