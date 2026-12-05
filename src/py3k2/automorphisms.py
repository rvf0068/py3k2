"""Automorphism and regular permutation-action utilities."""

from __future__ import annotations

from collections.abc import Iterable, Mapping

import networkx as nx
from networkx.algorithms.isomorphism import GraphMatcher


def is_automorphism(graph: nx.Graph, mapping: Mapping) -> bool:
    """Return whether mapping is an automorphism of an undirected graph."""
    if graph.is_directed() or graph.is_multigraph():
        raise TypeError("graph must be a simple undirected graph")
    vertices = set(graph)
    try:
        if set(mapping) != vertices or set(mapping.values()) != vertices:
            return False
        return all(
            graph.has_edge(mapping[u], mapping[v])
            for u, v in graph.edges
        )
    except (KeyError, TypeError):
        return False


def automorphisms(graph: nx.Graph):
    """Iterate over all automorphisms of graph as vertex mappings.

    Enumerating the full automorphism group can be expensive for highly
    symmetric graphs. The iterator avoids storing all mappings at once.
    """
    if graph.is_directed() or graph.is_multigraph():
        raise TypeError("graph must be a simple undirected graph")
    yield from GraphMatcher(graph, graph).isomorphisms_iter()


def is_regular_action(
    permutations: Iterable[Mapping],
    points: Iterable,
    *,
    graph: nx.Graph | None = None,
) -> bool:
    """Check whether permutations form a regular permutation group.

    Each permutation is supplied as a mapping from the point set to itself.
    The function checks bijectivity, identity, closure under composition,
    and regularity. When graph is provided, every permutation must also
    be a graph automorphism.
    """
    point_list = tuple(points)
    try:
        point_index = {point: i for i, point in enumerate(point_list)}
    except TypeError:
        return False
    if len(point_index) != len(point_list) or not point_list:
        return False
    if graph is not None and set(graph) != set(point_list):
        return False

    permutation_list: list[tuple[int, ...]] = []
    for mapping in permutations:
        try:
            if (
                set(mapping) != set(point_list)
                or set(mapping.values()) != set(point_list)
            ):
                return False
            permutation = tuple(point_index[mapping[point]] for point in point_list)
        except (KeyError, TypeError):
            return False
        if graph is not None and not is_automorphism(graph, mapping):
            return False
        permutation_list.append(permutation)

    permutation_set = set(permutation_list)
    if len(permutation_set) != len(permutation_list):
        return False
    if len(permutation_set) != len(point_list):
        return False

    identity = tuple(range(len(point_list)))
    if identity not in permutation_set:
        return False

    # With a finite set of bijections, identity and closure imply a subgroup.
    for left in permutation_set:
        for right in permutation_set:
            composition = tuple(left[right[i]] for i in range(len(point_list)))
            if composition not in permutation_set:
                return False

    # A group of degree n and order n is regular exactly when it is transitive.
    return all(
        len({permutation[i] for permutation in permutation_set}) == len(point_list)
        for i in range(len(point_list))
    )
