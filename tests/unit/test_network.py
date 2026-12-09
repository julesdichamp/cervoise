"""Unit tests of reaction and network declaration."""

import pytest

from cervoise.network import Reaction, ReactionNetwork
from cervoise.sparse import SparseVector


def infection(rate: float = 0.3) -> Reaction:
    """Return the infection S + I -> 2I on the state (S, I, R)."""
    return Reaction([1, 1, 0], [0, 2, 0], rate)


def test_dense_vectors_are_stored_sparse():
    """[1, 1, 0] -> [0, 2, 0] is stored as sparse N^A and M^A."""
    reaction = infection()

    assert isinstance(reaction.reactants, SparseVector)
    assert list(reaction.reactants) == [(0, 1), (1, 1)]
    assert list(reaction.products) == [(1, 2)]


def test_sparse_vectors_are_accepted_as_given():
    """A hop I_1 -> I_2 between two nodes of (S_1, I_1, S_2, I_2) uses unit vectors."""
    hop = Reaction(
        SparseVector.from_entries(4, {1: 1}), SparseVector.from_entries(4, {3: 1}), 0.5
    )

    assert hop.change.to_dense().tolist() == [0, -1, 0, 1]
    assert hop.size == 4


def test_change_is_products_minus_reactants():
    """For 2S + I -> 3I: r = (0, 3, 0) - (2, 1, 0) = (-2, 2, 0)."""
    gathering = Reaction([2, 1, 0], [0, 3, 0], 1.0)

    assert gathering.change.to_dense().tolist() == [-2, 2, 0]


def test_order_counts_reactants_with_multiplicity():
    """A gathering 2S + I -> 3I has order 3, a recovery I -> R order 1."""
    gathering = Reaction([2, 1, 0], [0, 3, 0], 1.0)
    recovery = Reaction([0, 1, 0], [0, 0, 1], 1.0)

    assert gathering.order == 3
    assert recovery.order == 1


def test_source_reaction_has_order_zero():
    """A birth with no reactant, 0 -> S, has order 0."""
    birth = Reaction([0, 0, 0], [1, 0, 0], 1.0)

    assert birth.order == 0


def test_reactions_compare_by_identity():
    """Two reactions built alike are distinct objects, and comparing never fails."""
    reaction = infection()

    assert reaction == reaction
    assert reaction != infection()


def test_reaction_cannot_be_modified():
    """The dataclass is frozen."""
    with pytest.raises(AttributeError):
        infection().rate = 1.0


def test_vectors_of_different_sizes_are_rejected():
    """Reactants of size 3 and products of size 2 do not describe one reaction."""
    with pytest.raises(ValueError, match="same size"):
        Reaction([1, 1, 0], [0, 2], 1.0)


@pytest.mark.parametrize(
    ("reactants", "products"), [([-1, 0], [0, 1]), ([1, 0], [0, -1])]
)
def test_negative_entries_are_rejected(reactants, products):
    """Stoichiometric coefficients are non-negative, on both sides."""
    with pytest.raises(ValueError, match="non-negative"):
        Reaction(reactants, products, 1.0)


def test_non_integer_entries_are_rejected():
    """A coefficient of 1.5 is not a number of individuals."""
    with pytest.raises(TypeError, match="integers"):
        Reaction([1.5, 0.0], [0, 1], 1.0)


@pytest.mark.parametrize("rate", [-1.0, float("inf"), float("nan")])
def test_invalid_rate_is_rejected(rate):
    """Negative, infinite and NaN rates are rejected."""
    with pytest.raises(ValueError, match="rate"):
        infection(rate)


def test_zero_rate_is_accepted():
    """A rate of zero is a valid, switched-off reaction."""
    assert infection(0.0).rate == pytest.approx(0.0, abs=0.0)


def test_network_stores_reactions_as_a_tuple():
    """A list of reactions given by the caller is stored as a tuple."""
    reaction = infection()
    network = ReactionNetwork(3, [reaction])

    assert network.num_species == 3
    assert isinstance(network.reactions, tuple)
    assert network.reactions[0] is reaction


def test_network_without_reactions_is_valid():
    """A network may have species and no reaction."""
    assert ReactionNetwork(1).reactions == ()


@pytest.mark.parametrize("num_species", [0, -1])
def test_network_needs_species(num_species):
    """A state vector needs at least one entry."""
    with pytest.raises(ValueError, match="at least one species"):
        ReactionNetwork(num_species)


@pytest.mark.parametrize("num_species", [3.0, True, "3"])
def test_number_of_species_must_be_an_int(num_species):
    """Floats, booleans and strings are not valid sizes."""
    with pytest.raises(TypeError, match="num_species"):
        ReactionNetwork(num_species)


def test_reaction_of_another_size_is_rejected():
    """With 2 species, a reaction over 3 species is rejected."""
    with pytest.raises(ValueError, match="Reaction 0 has vectors of size 3"):
        ReactionNetwork(2, (infection(),))
