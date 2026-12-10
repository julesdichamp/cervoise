r"""Integer vectors stored by their non-zero entries."""

from collections.abc import Iterator, Mapping
from dataclasses import dataclass, field

import numpy as np


def _read_only_integers(values: np.ndarray, name: str) -> np.ndarray:
    """Read-only one-dimensional integer copy of an array.

    Args:
        values: Array-like of integers.
        name: Name of the argument, used in error messages.

    Returns:
        A read-only ``int64`` copy of ``values``.

    Raises:
        TypeError: If the entries are not integers (floats and booleans included).
        ValueError: If the array is not one-dimensional.
    """
    array = np.asarray(values)

    # an empty list gives a float array: it is still a valid empty integer array
    if array.size == 0:
        array = array.astype(np.int64)

    if array.dtype == bool or not np.issubdtype(array.dtype, np.integer):
        raise TypeError(f"{name} must contain integers, got {values!r}.")

    if array.ndim != 1:
        raise ValueError(f"{name} must be one-dimensional, got shape {array.shape}.")

    copy = array.astype(np.int64)
    copy.flags.writeable = False

    return copy


@dataclass(frozen=True, eq=False)
class SparseVector:
    r"""Integer vector of :math:`\mathbb{Z}^{n}` stored by its non-zero entries.

    .. math::

        \mathbf{v} = \sum_k v_k\, \mathbf{e}_{i_k}

    where :math:`i_k` are the :attr:`indices` and :math:`v_k \ne 0` the
    :attr:`values`. Reactants :math:`N^A`, products :math:`M^A` and changes
    :math:`r^A = M^A - N^A` of a reaction are sparse vectors: a reaction only
    involves a few of the species, even when there are thousands of them.

    Instances compare by identity; compare contents with :meth:`to_dense` or by
    iterating over the entries.

    Attributes:
        size: Dimension :math:`n` of the vector.
        indices: Positions of the non-zero entries, sorted and unique, read-only.
        values: Non-zero entries, in the order of :attr:`indices`, read-only.
    """

    size: int
    indices: np.ndarray
    values: np.ndarray

    # entries as Python ints, for fast iteration in the simulation loop
    _pairs: tuple[tuple[int, int], ...] = field(init=False, repr=False)

    def __post_init__(self) -> None:
        """Validate the entries and freeze them.

        Raises:
            TypeError: If the size or an entry is not an integer.
            ValueError: If the size is negative, the arrays differ in length, an
                index is out of range, the indices are not sorted and unique, or a
                value is zero.
        """
        if not isinstance(self.size, int | np.integer) or isinstance(self.size, bool):
            raise TypeError(f"size must be an int, got {self.size!r}.")

        if self.size < 0:
            raise ValueError(f"size must be non-negative, got {self.size}.")

        indices = _read_only_integers(self.indices, "indices")
        values = _read_only_integers(self.values, "values")

        if indices.size != values.size:
            raise ValueError(
                f"indices and values must have the same length, got {indices.size} "
                f"and {values.size}."
            )

        if np.any(indices < 0) or np.any(indices >= self.size):
            raise ValueError(f"indices must lie in [0, {self.size}), got {indices}.")

        if np.any(np.diff(indices) <= 0):
            raise ValueError(f"indices must be sorted and unique, got {indices}.")

        if np.any(values == 0):
            raise ValueError(f"values must be non-zero, got {values}.")

        object.__setattr__(self, "size", int(self.size))
        object.__setattr__(self, "indices", indices)
        object.__setattr__(self, "values", values)
        object.__setattr__(
            self, "_pairs", tuple(zip(indices.tolist(), values.tolist(), strict=True))
        )

    @classmethod
    def from_entries(cls, size: int, entries: Mapping[int, int]) -> "SparseVector":
        """Sparse vector from its entries by index; zero entries are dropped.

        Args:
            size: Dimension of the vector.
            entries: Value of some entries, by index.

        Returns:
            The sparse vector with these entries and zeros elsewhere.
        """
        nonzero = sorted(
            (index, value) for index, value in entries.items() if value != 0
        )

        return cls(
            size=size,
            indices=np.array([index for index, _ in nonzero], dtype=np.int64),
            values=np.array([value for _, value in nonzero], dtype=np.int64),
        )

    @classmethod
    def from_dense(cls, dense: np.ndarray) -> "SparseVector":
        """Sparse vector from a dense one, for example ``[2, 1, 0]``.

        Args:
            dense: One-dimensional array-like of integers.

        Returns:
            The sparse vector with the same entries.

        Raises:
            TypeError: If the entries are not integers.
            ValueError: If ``dense`` is not one-dimensional.
        """
        array = _read_only_integers(dense, "dense vector")
        indices = np.flatnonzero(array)

        return cls(size=array.size, indices=indices, values=array[indices])

    def to_dense(self) -> np.ndarray:
        """Dense copy of the vector.

        Returns:
            Integer array of shape ``(size,)``.
        """
        dense = np.zeros(self.size, dtype=np.int64)
        dense[self.indices] = self.values

        return dense

    def __iter__(self) -> Iterator[tuple[int, int]]:
        """Iterate over the non-zero entries.

        Returns:
            An iterator over the pairs ``(index, value)``, by increasing index.
        """
        return iter(self._pairs)

    def __sub__(self, other: "SparseVector") -> "SparseVector":
        r"""Difference :math:`\mathbf{u} - \mathbf{v}` of two vectors of the same size.

        Args:
            other: The vector to subtract.

        Returns:
            The difference, without its zero entries.

        Raises:
            ValueError: If the sizes differ.
        """
        if other.size != self.size:
            raise ValueError(
                f"Cannot subtract a vector of size {other.size} from one of size "
                f"{self.size}."
            )

        entries = dict(self)

        for index, value in other:
            entries[index] = entries.get(index, 0) - value

        return SparseVector.from_entries(self.size, entries)
