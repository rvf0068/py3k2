"""Small finite groups represented by explicit multiplication tables.

The implementation deliberately uses ordinary Python data structures. It is
intended for the small and medium finite groups needed in exploratory graph
work, not as a replacement for GAP or a general-purpose computer algebra system.
"""

from __future__ import annotations

from collections import deque
from collections.abc import Callable, Iterable, Iterator, Sequence
from itertools import product
from typing import Generic, TypeVar

Element = TypeVar("Element")
NormalElement = TypeVar("NormalElement")
ActingElement = TypeVar("ActingElement")


class FiniteGroup(Generic[Element]):
    """A finite group whose elements are hashable Python objects.

    Parameters
    ----------
    elements:
        All group elements, listed exactly once.
    operation:
        A binary operation returning an element of elements.
    identity:
        The identity element.
    validate:
        Check the group axioms, including associativity. Validation takes
        cubic time in the group order; set it to False only when the table
        is independently certified.

    The multiplication table is stored internally as integer indices. This
    uses quadratic memory and makes subsequent operations inexpensive.
    """

    def __init__(
        self,
        elements: Iterable[Element],
        operation: Callable[[Element, Element], Element],
        identity: Element,
        *,
        validate: bool = True,
        name: str | None = None,
    ) -> None:
        self._elements = tuple(elements)
        if not self._elements:
            raise ValueError("a finite group must contain at least one element")

        try:
            self._index = {element: i for i, element in enumerate(self._elements)}
        except TypeError as exc:
            raise TypeError("group elements must be hashable") from exc
        if len(self._index) != len(self._elements):
            raise ValueError("elements must be distinct")
        if identity not in self._index:
            raise ValueError("identity must belong to elements")

        self._identity_index = self._index[identity]
        self.name = name

        rows: list[tuple[int, ...]] = []
        for left in self._elements:
            row: list[int] = []
            for right in self._elements:
                result = operation(left, right)
                try:
                    row.append(self._index[result])
                except (KeyError, TypeError) as exc:
                    raise ValueError(
                        f"operation is not closed: {left!r} * {right!r} "
                        f"produced {result!r}"
                    ) from exc
            rows.append(tuple(row))
        self._table = tuple(rows)

        if validate:
            self._validate_group_axioms()
        self._inverse_indices = self._compute_inverses()

    @classmethod
    def from_table(
        cls,
        elements: Sequence[Element],
        table: Sequence[Sequence[Element]],
        identity: Element,
        *,
        validate: bool = True,
        name: str | None = None,
    ) -> FiniteGroup[Element]:
        """Build a group from a square table whose entries are elements."""
        values = tuple(elements)
        if len(table) != len(values) or any(len(row) != len(values) for row in table):
            raise ValueError(
                "multiplication table must be square of order len(elements)"
            )
        indices = {value: i for i, value in enumerate(values)}
        try:
            index_table = tuple(tuple(indices[value] for value in row) for row in table)
        except (KeyError, TypeError) as exc:
            raise ValueError("every table entry must belong to elements") from exc

        return cls(
            values,
            lambda left, right: values[index_table[indices[left]][indices[right]]],
            identity,
            validate=validate,
            name=name,
        )

    def _validate_group_axioms(self) -> None:
        n = len(self._elements)
        e = self._identity_index
        for i in range(n):
            if self._table[e][i] != i or self._table[i][e] != i:
                raise ValueError("the specified identity is not a two-sided identity")

        for i in range(n):
            if not any(
                self._table[i][j] == e and self._table[j][i] == e
                for j in range(n)
            ):
                raise ValueError(
                    f"element {self._elements[i]!r} has no two-sided inverse"
                )

        for i in range(n):
            for j in range(n):
                ij = self._table[i][j]
                for k in range(n):
                    if self._table[ij][k] != self._table[i][self._table[j][k]]:
                        raise ValueError("multiplication is not associative")

    def _compute_inverses(self) -> tuple[int, ...]:
        e = self._identity_index
        inverses: list[int] = []
        for i, row in enumerate(self._table):
            inverse = next(
                j
                for j in range(len(self._elements))
                if row[j] == e and self._table[j][i] == e
            )
            inverses.append(inverse)
        return tuple(inverses)

    @property
    def elements(self) -> tuple[Element, ...]:
        """The elements in the order used by the multiplication table."""
        return self._elements

    @property
    def identity(self) -> Element:
        """The identity element."""
        return self._elements[self._identity_index]

    @property
    def group_order(self) -> int:
        """The order of the group."""
        return len(self._elements)

    @property
    def multiplication_table(self) -> tuple[tuple[Element, ...], ...]:
        """Return the multiplication table with element values, not indices."""
        return tuple(
            tuple(self._elements[index] for index in row) for row in self._table
        )

    def __len__(self) -> int:
        return self.group_order

    def __iter__(self) -> Iterator[Element]:
        return iter(self._elements)

    def __contains__(self, element: object) -> bool:
        return element in self._index

    def __repr__(self) -> str:
        label = f" {self.name}" if self.name else ""
        return f"FiniteGroup{label} (order {self.group_order})"

    def multiply(self, left: Element, right: Element) -> Element:
        """Return left * right."""
        try:
            i = self._index[left]
            j = self._index[right]
        except (KeyError, TypeError) as exc:
            raise ValueError("both operands must belong to this group") from exc
        return self._elements[self._table[i][j]]

    def inverse(self, element: Element) -> Element:
        """Return the two-sided inverse of element."""
        try:
            i = self._index[element]
        except (KeyError, TypeError) as exc:
            raise ValueError("element must belong to this group") from exc
        return self._elements[self._inverse_indices[i]]

    def element_order(self, element: Element) -> int:
        """Return the order of one group element."""
        if element not in self._index:
            raise ValueError("element must belong to this group")
        value = self.identity
        for exponent in range(1, self.group_order + 1):
            value = self.multiply(value, element)
            if value == self.identity:
                return exponent
        raise RuntimeError("invalid multiplication table: element has no finite order")

    def is_abelian(self) -> bool:
        """Return whether the group is abelian."""
        return all(
            self._table[i][j] == self._table[j][i]
            for i in range(self.group_order)
            for j in range(self.group_order)
        )

    def subgroup_generated(self, generators: Iterable[Element]) -> frozenset[Element]:
        """Return the subgroup generated by generators."""
        gens = tuple(generators)
        if any(g not in self._index for g in gens):
            raise ValueError("all generators must belong to the group")
        steps = gens + tuple(self.inverse(g) for g in gens)
        seen = {self.identity}
        frontier = [self.identity]
        while frontier:
            current = frontier.pop()
            for generator in steps:
                product_element = self.multiply(current, generator)
                if product_element not in seen:
                    seen.add(product_element)
                    frontier.append(product_element)
        return frozenset(seen)

    def is_generating_set(self, generators: Iterable[Element]) -> bool:
        """Return whether generators generate the whole group."""
        return len(self.subgroup_generated(generators)) == self.group_order


def cyclic_group(order: int) -> FiniteGroup[int]:
    """Return the additive cyclic group Z/order Z."""
    if not isinstance(order, int) or isinstance(order, bool) or order < 1:
        raise ValueError("order must be a positive integer")
    return FiniteGroup(
        range(order),
        lambda a, b: (a + b) % order,
        0,
        name=f"C{order}",
    )


def direct_product(*groups: FiniteGroup) -> FiniteGroup[tuple]:
    """Return the direct product of one or more finite groups."""
    if not groups:
        raise ValueError("direct_product requires at least one group")
    elements = tuple(product(*(group.elements for group in groups)))
    identity = tuple(group.identity for group in groups)

    def operation(left: tuple, right: tuple) -> tuple:
        return tuple(
            group.multiply(a, b)
            for group, a, b in zip(groups, left, right, strict=True)
        )

    label = " × ".join(group.name or f"G{len(group)}" for group in groups)
    return FiniteGroup(elements, operation, identity, name=label)


def semidirect_product(
    normal: FiniteGroup[NormalElement],
    acting: FiniteGroup[ActingElement],
    action: Callable[[ActingElement, NormalElement], NormalElement],
) -> FiniteGroup[tuple[NormalElement, ActingElement]]:
    """Return normal ⋊ acting for a specified action by automorphisms.

    action(h, n) means the image of n under the automorphism associated with
    h. The multiplication convention is

        (n, h) * (m, k) = (n * action(h, m), h * k).

    The function checks that the supplied action is a homomorphism from the
    acting group to the automorphism group of the normal group.
    """
    for h in acting.elements:
        images = tuple(action(h, n) for n in normal.elements)
        if len(set(images)) != len(normal):
            raise ValueError("each action map must be a bijection")
        if any(image not in normal for image in images):
            raise ValueError("action maps must take values in the normal group")
        for n in normal.elements:
            for m in normal.elements:
                if action(h, normal.multiply(n, m)) != normal.multiply(
                    action(h, n), action(h, m)
                ):
                    raise ValueError("each action map must be a group automorphism")

    for h in acting.elements:
        for k in acting.elements:
            hk = acting.multiply(h, k)
            for n in normal.elements:
                if action(hk, n) != action(h, action(k, n)):
                    raise ValueError("action must satisfy the group action law")

    for n in normal.elements:
        if action(acting.identity, n) != n:
            raise ValueError("the identity of the acting group must act trivially")

    elements = tuple(product(normal.elements, acting.elements))
    identity = (normal.identity, acting.identity)

    def operation(
        left: tuple[NormalElement, ActingElement],
        right: tuple[NormalElement, ActingElement],
    ) -> tuple[NormalElement, ActingElement]:
        n, h = left
        m, k = right
        return (
            normal.multiply(n, action(h, m)),
            acting.multiply(h, k),
        )

    label = f"{normal.name or 'N'} ⋊ {acting.name or 'H'}"
    return FiniteGroup(elements, operation, identity, name=label)


class GroupConstructionLimit(RuntimeError):
    """Raised when a generated permutation group exceeds its order limit."""


def permutation_group(
    generators: Iterable[Sequence[int]],
    *,
    degree: int | None = None,
    max_order: int = 100_000,
    name: str | None = None,
) -> FiniteGroup[tuple[int, ...]]:
    """Construct the finite permutation group generated by given permutations.

    A permutation is a sequence p where p[i] is the image of i. Products use
    the convention (p*q)(i) = p(q(i)). The group is generated by the supplied
    permutations and their inverses, using a breadth-first closure algorithm.
    Set max_order to protect against unexpectedly large generated groups.

    If the generator list is empty, degree must be specified; the result is
    the trivial group acting on that many points.
    """
    generator_list = tuple(tuple(generator) for generator in generators)
    if degree is None:
        if not generator_list:
            raise ValueError("degree is required when no generators are supplied")
        degree = len(generator_list[0])
    if not isinstance(degree, int) or isinstance(degree, bool) or degree < 0:
        raise ValueError("degree must be a nonnegative integer")
    if not isinstance(max_order, int) or isinstance(max_order, bool) or max_order < 1:
        raise ValueError("max_order must be a positive integer")

    identity = tuple(range(degree))
    normalized: list[tuple[int, ...]] = []
    for generator in generator_list:
        if len(generator) != degree or set(generator) != set(range(degree)):
            raise ValueError("each generator must be a permutation of range(degree)")
        if generator != identity and generator not in normalized:
            normalized.append(generator)

    def compose(left: tuple[int, ...], right: tuple[int, ...]) -> tuple[int, ...]:
        return tuple(left[right[i]] for i in range(degree))

    def inverse(permutation: tuple[int, ...]) -> tuple[int, ...]:
        result = [0] * degree
        for source, target in enumerate(permutation):
            result[target] = source
        return tuple(result)

    steps = tuple(normalized) + tuple(inverse(p) for p in normalized)
    elements = [identity]
    seen = {identity}
    frontier = deque([identity])
    while frontier:
        current = frontier.popleft()
        for step in steps:
            candidate = compose(current, step)
            if candidate not in seen:
                if len(elements) >= max_order:
                    raise GroupConstructionLimit(
                        f"generated group order exceeds max_order={max_order}"
                    )
                seen.add(candidate)
                elements.append(candidate)
                frontier.append(candidate)

    group_name = name or f"Permutation group of degree {degree}"
    return FiniteGroup(
        elements,
        compose,
        identity,
        validate=False,
        name=group_name,
    )
