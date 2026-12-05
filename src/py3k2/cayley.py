"""Cayley graph construction for the FiniteGroup class."""

from __future__ import annotations

from collections.abc import Iterable

import networkx as nx

from py3k2.groups import FiniteGroup


def is_generating_set(group: FiniteGroup, generators: Iterable) -> bool:
    """Return whether generators generate group."""
    return group.is_generating_set(generators)


def cayley_graph(
    group: FiniteGroup,
    generators: Iterable,
    *,
    directed: bool = False,
) -> nx.Graph:
    """Construct the right Cayley graph Cay(group, generators).

    Vertices are the actual elements of group. Edges join g to g*s. For an
    undirected graph, the generating set must be inverse closed and must not
    contain the identity. The set need not generate the whole group; in that
    case the Cayley graph is disconnected.
    """
    steps = tuple(dict.fromkeys(generators))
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
        group_order=group.group_order,
        generators=steps,
        directed=directed,
    )
    return graph


def left_regular_action(group: FiniteGroup) -> tuple[dict, ...]:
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
