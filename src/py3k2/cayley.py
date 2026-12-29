"""Cayley graph construction for finite-group backends."""

from __future__ import annotations

from collections.abc import Iterable

import networkx as nx

from py3k2.group_protocol import GroupProtocol, generates_group


def is_generating_set(group: GroupProtocol, generators: Iterable) -> bool:
    """Return whether generators generate group."""
    return generates_group(group, generators)


def type2_cayley_generators(group: GroupProtocol, a, b) -> tuple:
    """Return the six generators in the Type-2 locally-3K2 construction.

    The returned tuple is

        (a, a^-1, b, b^-1, a^-1*b, b^-1*a).

    This is a candidate-construction helper, not a certificate that the
    resulting Cayley graph is locally 3K2. In particular, callers should
    check that the six entries are distinct, that they generate the group,
    and that the graph passes is_locally_3k2.
    """
    if a not in group or b not in group:
        raise ValueError("a and b must belong to the group")
    a_inverse = group.inverse(a)
    b_inverse = group.inverse(b)
    return (
        a,
        a_inverse,
        b,
        b_inverse,
        group.multiply(a_inverse, b),
        group.multiply(b_inverse, a),
    )


def _normalize_generator(group: GroupProtocol, generator):
    """Use a backend's optional canonical representation hook, if present."""
    normalize = getattr(group, "normalize_element", None)
    return normalize(generator) if callable(normalize) else generator


def cayley_graph(
    group: GroupProtocol,
    generators: Iterable,
    *,
    directed: bool = False,
) -> nx.Graph:
    """Construct the right Cayley graph Cay(group, generators).

    Vertices are the actual elements of group. Edges join g to g*s. For an
    undirected graph, the generating set must be inverse closed and must not
    contain the identity. The set need not generate the whole group; in that
    case the Cayley graph is disconnected.

    Backends may expose normalize_element(element) to canonicalize equivalent
    representations before validation and graph construction.
    """
    steps = tuple(
        dict.fromkeys(
            _normalize_generator(group, generator) for generator in generators
        )
    )
    if any(step not in group for step in steps):
        raise ValueError("all generators must belong to the group")
    if group.identity in steps:
        raise ValueError("the identity cannot be a Cayley graph generator")
    if not directed and any(group.inverse(step) not in steps for step in steps):
        raise ValueError("an undirected Cayley graph requires an inverse-closed set")

    graph: nx.Graph = nx.DiGraph() if directed else nx.Graph()
    graph.add_nodes_from(group.elements)
    graph.add_edges_from(
        (element, group.multiply(element, step))
        for element in group.elements
        for step in steps
    )
    graph.graph.update(
        cayley=True,
        cayley_side="right",
        group_order=len(group),
        generators=steps,
        directed=directed,
    )
    return graph


def left_regular_action(group: GroupProtocol) -> tuple[dict, ...]:
    """Return the left-regular action as element-to-element permutations.

    Each permutation is left multiplication by one group element. These
    permutations are automorphisms of the right Cayley graph.
    """
    return tuple(
        {
            element: group.multiply(multiplier, element)
            for element in group.elements
        }
        for multiplier in group.elements
    )
