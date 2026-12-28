"""Optional adapter for SymPy permutation groups.

SymPy uses Schreier--Sims algorithms for group order and membership instead
of requiring py3k2 to construct a full multiplication table. A complete
Cayley graph still needs all group elements, so enumeration is explicit and
guarded by a configurable order limit.
"""

from __future__ import annotations

from collections.abc import Iterator, Sequence
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from sympy.combinatorics import Permutation, PermutationGroup


class GroupEnumerationLimit(RuntimeError):
    """Raised when materializing a SymPy group would exceed its order limit."""


class SymPyPermutationGroup:
    """Adapt a SymPy PermutationGroup to py3k2's group protocol.

    Parameters
    ----------
    group:
        A SymPy PermutationGroup.
    max_order:
        Maximum group order allowed when elements are materialized. Set to
        None to disable the guard. The default prevents accidentally
        constructing a huge Cayley graph.

    Notes
    -----
    Group order and membership use SymPy's permutation-group algorithms.
    Accessing elements, iterating, or taking len does not build a
    multiplication table. The elements are cached after their first
    enumeration. SymPy composes permutations in the opposite operand order
    from py3k2's convention, so multiply reverses the operands when composing.
    All accepted permutations are normalized to the group's degree.
    """

    def __init__(
        self,
        group: PermutationGroup,
        *,
        max_order: int | None = 100_000,
        name: str | None = None,
    ) -> None:
        try:
            from sympy.combinatorics import PermutationGroup
        except ImportError as exc:
            raise ImportError(
                "SymPyPermutationGroup requires the optional sympy dependency; "
                "install it with pip install py3k2[sympy]."
            ) from exc

        if not isinstance(group, PermutationGroup):
            raise TypeError("group must be a sympy.combinatorics.PermutationGroup")
        if max_order is not None and (
            not isinstance(max_order, int)
            or isinstance(max_order, bool)
            or max_order < 1
        ):
            raise ValueError("max_order must be a positive integer or None")

        self._group = group
        self._order = int(group.order())
        self.max_order = max_order
        self.name = name or "SymPy permutation group"
        self._elements: tuple[Permutation, ...] | None = None

    def _normalize(self, element: Permutation) -> Permutation:
        """Return an equivalent permutation represented at the group degree."""
        return element.resize(self._group.degree)

    @property
    def identity(self) -> Permutation:
        """Return the identity permutation."""
        return self._group.identity

    @property
    def group_order(self) -> int:
        """Return the group order without enumerating all elements."""
        return self._order

    @property
    def elements(self) -> Sequence[Permutation]:
        """Materialize and cache all elements using Schreier--Sims."""
        if self.max_order is not None and self._order > self.max_order:
            raise GroupEnumerationLimit(
                f"group order {self._order} exceeds max_order={self.max_order}; "
                "raise the limit explicitly to enumerate its elements"
            )
        if self._elements is None:
            elements = tuple(self._group.generate_schreier_sims())
            if len(elements) != self._order:
                raise RuntimeError(
                    "SymPy enumeration returned a number of elements "
                    "different from the computed group order"
                )
            self._elements = elements
        return self._elements

    def __len__(self) -> int:
        """Return the group order without materializing the elements."""
        return self._order

    def __iter__(self) -> Iterator[Permutation]:
        return iter(self.elements)

    def __contains__(self, element: object) -> bool:
        """Check membership after normalizing harmless trailing fixed points."""
        from sympy.combinatorics import Permutation

        if not isinstance(element, Permutation):
            return False
        try:
            normalized = self._normalize(element)
            return bool(self._group.contains(normalized, strict=True))
        except (TypeError, ValueError):
            return False

    def multiply(self, left: Permutation, right: Permutation) -> Permutation:
        """Return left * right, meaning left(right(point)).

        SymPy's a * b applies a first and then b. Reversing the operands
        therefore implements py3k2's left-after-right convention.
        """
        if left not in self or right not in self:
            raise ValueError("both operands must belong to this group")
        left = self._normalize(left)
        right = self._normalize(right)
        return self._normalize(right * left)

    def inverse(self, element: Permutation) -> Permutation:
        """Return the inverse, represented at the group's degree."""
        if element not in self:
            raise ValueError("element must belong to this group")
        return self._normalize(self._normalize(element) ** -1)

    def is_generating_set(self, generators: Sequence[Permutation]) -> bool:
        """Test generation using SymPy's Schreier--Sims group-order routine."""
        from sympy.combinatorics import PermutationGroup

        steps = tuple(dict.fromkeys(generators))
        if any(generator not in self for generator in steps):
            raise ValueError("all generators must belong to the group")
        normalized_steps = tuple(
            dict.fromkeys(self._normalize(generator) for generator in steps)
        )
        if not normalized_steps:
            return self._order == 1
        subgroup = PermutationGroup(list(normalized_steps))
        return int(subgroup.order()) == self._order

    def __repr__(self) -> str:
        return f"{self.name} (order {self._order})"
