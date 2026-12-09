r"""Declaration of reaction networks: reactions with their rate constants."""

import math
from collections.abc import Sequence
from dataclasses import dataclass, field

import numpy as np

from cervoise.sparse import SparseVector


def _as_sparse(vector: SparseVector | Sequence[int] | np.ndarray) -> SparseVector:
    """Sparse vector from a sparse or dense one.

    Args:
        vector: A sparse vector, or a dense array-like of integers.

    Returns:
        The vector as a :class:`~cervoise.sparse.SparseVector`.
    """
    if isinstance(vector, SparseVector):
        return vector

    return SparseVector.from_dense(vector)


@dataclass(frozen=True, eq=False)
class Reaction:
    r"""One reaction of a network, with its rate constant.

    A reaction :math:`A` consumes the reactants :math:`N^A` and creates the products
    :math:`M^A`, two vectors of non-negative integers indexed by the species (the
    positions of the state vector),

    .. math::

        \sum_s N^A_s\, X_s \;\longrightarrow\; \sum_s M^A_s\, X_s,

    and changes the counts by :math:`r^A = M^A - N^A`. Its order is the number of
    reactants counted with multiplicity, :math:`|N^A| = \sum_s N^A_s`. For example,
    with the state :math:`(S, I, R)`, the infection :math:`S + I \to 2I` has
    :math:`N^A = (1, 1, 0)`, :math:`M^A = (0, 2, 0)` and :math:`r^A = (-1, 1, 0)`.

    The vectors may be given dense (``[1, 1, 0]``) or as
    :class:`~cervoise.sparse.SparseVector`; they are stored sparse. Infections,
    recoveries and, later, travel between regions are all reactions of this form.

    The rate is the **rate constant** :math:`k_A`, the rate of one group of
    reactants, so that the propensity is
    :math:`a_A(\mathbf{x}) = k_A \prod_s x_s^{\underline{N^A_s}}`. For a
    first-order reaction it is the usual rate (the inverse of a mean duration). For
    higher orders it depends on the population: an infection with transmission rate
    :math:`\beta` in a population of :math:`N` has :math:`k = \beta / N`. Model
    builders do this conversion with :func:`cervoise.rates.rate_constant`.

    Instances compare by identity.

    Attributes:
        reactants: Reactant vector :math:`N^A`.
        products: Product vector :math:`M^A`, of the same size.
        rate: Rate constant :math:`k_A`, finite and non-negative.
        change: Change vector :math:`r^A = M^A - N^A`, computed from the others.
    """

    reactants: SparseVector
    products: SparseVector
    rate: float
    change: SparseVector = field(init=False)

    def __post_init__(self) -> None:
        """Validate the reaction and compute its change vector.

        Raises:
            TypeError: If a vector entry is not an integer.
            ValueError: If the vectors differ in size or have a negative entry, or if
                the rate is negative or not finite.
        """
        reactants = _as_sparse(self.reactants)
        products = _as_sparse(self.products)

        if reactants.size != products.size:
            raise ValueError(
                f"Reactants and products must have the same size, got "
                f"{reactants.size} and {products.size}."
            )

        if np.any(reactants.values < 0) or np.any(products.values < 0):
            raise ValueError(
                "Reactant and product entries must be non-negative, got "
                f"{reactants.to_dense()} -> {products.to_dense()}."
            )

        if not math.isfinite(self.rate) or self.rate < 0.0:
            raise ValueError(f"rate must be finite and non-negative, got {self.rate}.")

        # frozen dataclass: bypass the frozen __setattr__ to store the sparse vectors
        object.__setattr__(self, "reactants", reactants)
        object.__setattr__(self, "products", products)
        object.__setattr__(self, "change", products - reactants)

    @property
    def size(self) -> int:
        """Number of species the vectors are indexed by.

        Returns:
            The size of :attr:`reactants` and :attr:`products`.
        """
        return self.reactants.size

    @property
    def order(self) -> int:
        r"""Order :math:`|N^A| = \sum_s N^A_s` of the reaction.

        Returns:
            The number of reactants, counted with multiplicity.
        """
        return int(self.reactants.values.sum())


@dataclass(frozen=True)
class ReactionNetwork:
    """Reactions acting on one state vector of species counts.

    The species are only positions in the state vector: the network does not name
    them. The meaning of each position belongs to the model that builds the network
    (for example the constants ``S, I, R = 0, 1, 2`` of :mod:`cervoise.models`).

    The network is the complete model for the simulators: they only read the
    reaction vectors and rate constants.

    Attributes:
        num_species: Length of the state vector, and of every reaction vector.
        reactions: Reactions of the network.
    """

    num_species: int
    reactions: tuple[Reaction, ...] = ()

    def __post_init__(self) -> None:
        """Validate the network.

        Raises:
            TypeError: If ``num_species`` is not an integer.
            ValueError: If there is no species, or a reaction has vectors of another
                size than ``num_species``.
        """
        # accept any sequence of reactions from the caller, store a tuple
        object.__setattr__(self, "reactions", tuple(self.reactions))

        if not isinstance(self.num_species, int) or isinstance(self.num_species, bool):
            raise TypeError(f"num_species must be an int, got {self.num_species!r}.")

        if self.num_species < 1:
            raise ValueError(
                f"A network needs at least one species, got {self.num_species}."
            )

        for position, reaction in enumerate(self.reactions):
            if reaction.size != self.num_species:
                raise ValueError(
                    f"Reaction {position} has vectors of size {reaction.size}, "
                    f"expected {self.num_species} (one entry per species)."
                )
