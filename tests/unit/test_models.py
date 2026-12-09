"""Unit tests of the ready-made networks."""

import pytest

from cervoise.models import I, R, S, sir


def test_sir_species_and_reactions():
    """SIR has 3 species, an infection S + I -> 2I and a recovery I -> R."""
    network = sir(0.3, 0.1)
    infection, recovery = network.reactions

    assert network.num_species == 3
    assert infection.reactants.to_dense().tolist() == [1, 1, 0]
    assert infection.products.to_dense().tolist() == [0, 2, 0]
    assert recovery.reactants.to_dense().tolist() == [0, 1, 0]
    assert recovery.products.to_dense().tolist() == [0, 0, 1]


def test_sir_rates_are_rates_per_head():
    """The rates given to sir are stored unchanged."""
    infection, recovery = sir(0.3, 0.1).reactions

    assert infection.rate == pytest.approx(0.3, rel=1e-12)
    assert recovery.rate == pytest.approx(0.1, rel=1e-12)


def test_sir_positions():
    """S, I and R are the positions 0, 1 and 2 of the state vector."""
    assert (S, I, R) == (0, 1, 2)
