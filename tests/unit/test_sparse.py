"""Unit tests of sparse integer vectors."""

import numpy as np
import pytest

from cervoise.sparse import SparseVector


def test_from_dense_keeps_only_non_zero_entries():
    """[2, 0, -1, 0] has entries 2 at index 0 and -1 at index 2."""
    vector = SparseVector.from_dense([2, 0, -1, 0])

    assert vector.size == 4
    assert vector.indices.tolist() == [0, 2]
    assert vector.values.tolist() == [2, -1]


def test_to_dense_inverts_from_dense():
    """Dense -> sparse -> dense gives back [0, 3, 0, 1]."""
    assert SparseVector.from_dense([0, 3, 0, 1]).to_dense().tolist() == [0, 3, 0, 1]


def test_zero_vector_has_no_entry():
    """[0, 0, 0] is stored with no entry and keeps its size."""
    vector = SparseVector.from_dense([0, 0, 0])

    assert vector.size == 3
    assert list(vector) == []


def test_from_entries_sorts_and_drops_zeros():
    """Entries {3: 1, 0: 2, 1: 0} in size 5 are (0, 2), (3, 1)."""
    vector = SparseVector.from_entries(5, {3: 1, 0: 2, 1: 0})

    assert list(vector) == [(0, 2), (3, 1)]


def test_iteration_gives_python_int_pairs():
    """Iterating gives (index, value) pairs of Python ints, by increasing index."""
    pairs = list(SparseVector.from_dense([0, 5, 7]))

    assert pairs == [(1, 5), (2, 7)]
    assert all(type(number) is int for pair in pairs for number in pair)


def test_difference_of_products_and_reactants():
    """For 2S + I -> 3I: r = (0, 3, 0) - (2, 1, 0) = (-2, 2, 0)."""
    products = SparseVector.from_dense([0, 3, 0])
    reactants = SparseVector.from_dense([2, 1, 0])

    assert (products - reactants).to_dense().tolist() == [-2, 2, 0]


def test_difference_drops_cancelled_entries():
    """For a catalyst C in S + C -> I + C, the entry of C cancels: no entry left."""
    products = SparseVector.from_dense([0, 1, 1])
    reactants = SparseVector.from_dense([1, 1, 0])

    assert list(products - reactants) == [(0, -1), (2, 1)]


def test_difference_rejects_different_sizes():
    """Vectors of sizes 2 and 3 cannot be subtracted."""
    with pytest.raises(ValueError, match="size"):
        SparseVector.from_dense([1, 0]) - SparseVector.from_dense([1, 0, 0])


def test_entries_are_read_only_copies():
    """Changing the input array later has no effect, and the stored ones are locked."""
    indices = np.array([0, 2])
    vector = SparseVector(size=3, indices=indices, values=np.array([1, 1]))
    indices[0] = 1

    assert vector.indices.tolist() == [0, 2]

    with pytest.raises(ValueError, match="read-only"):
        vector.values[0] = 5


def test_fields_cannot_be_reassigned():
    """The dataclass is frozen."""
    vector = SparseVector.from_dense([1])

    with pytest.raises(AttributeError):
        vector.size = 2


@pytest.mark.parametrize("size", [2.0, True, "2"])
def test_size_must_be_an_int(size):
    """Floats, booleans and strings are not valid sizes."""
    with pytest.raises(TypeError, match="size"):
        SparseVector(size=size, indices=[], values=[])


def test_size_must_be_non_negative():
    """A negative size is invalid."""
    with pytest.raises(ValueError, match="non-negative"):
        SparseVector(size=-1, indices=[], values=[])


@pytest.mark.parametrize("values", [[1.0], [True], ["1"]])
def test_values_must_be_integers(values):
    """Floats, booleans and strings are not valid entries."""
    with pytest.raises(TypeError, match="integers"):
        SparseVector(size=2, indices=[0], values=values)


def test_dense_vector_must_be_one_dimensional():
    """A matrix is not a vector."""
    with pytest.raises(ValueError, match="one-dimensional"):
        SparseVector.from_dense([[1, 0], [0, 1]])


def test_indices_and_values_must_have_the_same_length():
    """Two indices with one value are inconsistent."""
    with pytest.raises(ValueError, match="same length"):
        SparseVector(size=3, indices=[0, 1], values=[1])


@pytest.mark.parametrize("index", [-1, 3])
def test_indices_must_be_in_range(index):
    """In size 3 the indices are 0, 1 and 2."""
    with pytest.raises(ValueError, match="lie in"):
        SparseVector(size=3, indices=[index], values=[1])


@pytest.mark.parametrize("indices", [[1, 0], [1, 1]])
def test_indices_must_be_sorted_and_unique(indices):
    """Decreasing or repeated indices are rejected."""
    with pytest.raises(ValueError, match="sorted and unique"):
        SparseVector(size=3, indices=indices, values=[1, 1])


def test_values_must_be_non_zero():
    """A stored zero would be a useless entry."""
    with pytest.raises(ValueError, match="non-zero"):
        SparseVector(size=3, indices=[0], values=[0])
