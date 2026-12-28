"""Structural interface shared by finite-group backends."""

from __future__ import annotations

from collections.abc import Hashable, Iterable, Iterator, Sequence
from typing import Protocol, TypeVar

Element = TypeVar("Element", bound=Hashable)


class GroupProtocol(Protocol[Element]):
    """Minimal finite-group interface required by py3k2 graph algorithms.

    Implementations must expose all elements exactly once, and each element
    must be hashable. Hashability is required by membership-based closure
    algorithms and by NetworkX when group elements are used as graph nodes.
    The protocol does not prescribe how elements or multiplication are
    represented; in particular, it does not require a multiplication table.
    """

    @property
    def elements(self) -> Sequence[Element]:
        """All group elements, each listed exactly once."""

    @property
    def identity(self) -> Element:
        """The identity element."""

    def __len__(self) -> int:
        """Return the group order."""

    def __iter__(self) -> Iterator[Element]:
        """Iterate over all group elements."""

    def __contains__(self, element: object) -> bool:
        """Return whether element belongs to the group."""

    def multiply(self, left: Element, right: Element) -> Element:
        """Return the product left * right."""

    def inverse(self, element: Element) -> Element:
        """Return the two-sided inverse of element."""


def generates_group(
    group: GroupProtocol[Element], generators: Iterable[Element]
) -> bool:
    """Return whether generators generate the group.

    This generic breadth-first closure avoids requiring a backend-specific
    subgroup implementation. Backends may provide faster specialized methods.
    """
    steps = tuple(dict.fromkeys(generators))
    if any(generator not in group for generator in steps):
        raise ValueError("all generators must belong to the group")

    specialized = getattr(group, "is_generating_set", None)
    if callable(specialized):
        return bool(specialized(steps))

    steps += tuple(group.inverse(generator) for generator in steps)

    seen = {group.identity}
    frontier = [group.identity]
    while frontier:
        current = frontier.pop()
        for step in steps:
            candidate = group.multiply(current, step)
            if candidate not in seen:
                seen.add(candidate)
                if len(seen) == len(group):
                    return True
                frontier.append(candidate)
    return len(seen) == len(group)
