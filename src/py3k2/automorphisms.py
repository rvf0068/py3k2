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



class SearchLimitExceeded(RuntimeError):
    """Raised when an exhaustive regular-subgroup search exceeds a safety cap."""


def find_regular_automorphism_subgroup(
    graph: nx.Graph,
    *,
    max_automorphisms: int = 10_000,
    max_subgroups: int = 100_000,
) -> tuple[dict, ...] | None:
    """Find a regular subgroup of Aut(graph), or return None if none exists.

    The automorphism group is enumerated with NetworkX, then its subgroups of
    order |V(graph)| are explored by adjoining one generator at a time. Only
    semiregular subgroups are retained: every nonidentity element must fix no
    vertex. A semiregular subgroup of order |V| acts regularly.

    This is an exhaustive search for graphs whose automorphism group and
    subgroup lattice fit within the supplied limits. If either limit is
    exceeded, SearchLimitExceeded is raised instead of returning a possibly
    incorrect negative answer.

    A graph is a Cayley graph (allowing a disconnected Cayley graph when the
    connection set does not generate the group) exactly when this search
    finds a regular subgroup.
    """
    if graph.is_directed() or graph.is_multigraph():
        raise TypeError("graph must be a simple undirected graph")
    vertices = tuple(graph)
    degree = len(vertices)
    if degree == 0:
        return None
    if max_automorphisms < 1 or max_subgroups < 1:
        raise ValueError("search limits must be positive integers")

    point_index = {vertex: i for i, vertex in enumerate(vertices)}
    elements: list[tuple[int, ...]] = []
    for mapping in automorphisms(graph):
        if len(elements) >= max_automorphisms:
            raise SearchLimitExceeded(
                f"automorphism count exceeds max_automorphisms={max_automorphisms}"
            )
        elements.append(tuple(point_index[mapping[v]] for v in vertices))

    identity = tuple(range(degree))
    automorphism_set = set(elements)
    if len(automorphism_set) != len(elements):
        raise RuntimeError("automorphism enumeration returned duplicate permutations")
    if identity not in automorphism_set:
        raise RuntimeError("automorphism enumeration omitted the identity")
    if len(automorphism_set) < degree:
        return None

    def compose(
        left: tuple[int, ...], right: tuple[int, ...]
    ) -> tuple[int, ...]:
        return tuple(left[right[i]] for i in range(degree))

    inverse_cache: dict[tuple[int, ...], tuple[int, ...]] = {}

    def inverse(permutation: tuple[int, ...]) -> tuple[int, ...]:
        if permutation not in inverse_cache:
            result = [0] * degree
            for source, target in enumerate(permutation):
                result[target] = source
            inverse_cache[permutation] = tuple(result)
        return inverse_cache[permutation]

    def semiregular(subgroup: frozenset[tuple[int, ...]]) -> bool:
        return all(
            len({permutation[i] for permutation in subgroup}) == len(subgroup)
            for i in range(degree)
        )

    def generated_subgroup(
        subgroup: frozenset[tuple[int, ...]],
        generator: tuple[int, ...],
    ) -> frozenset[tuple[int, ...]] | None:
        steps = tuple(subgroup) + (generator, inverse(generator))
        closure = {identity}
        frontier = [identity]
        while frontier:
            current = frontier.pop()
            for step in steps:
                candidate = compose(current, step)
                if candidate not in closure:
                    if candidate not in automorphism_set:
                        raise RuntimeError(
                            "automorphism set is not closed under composition"
                        )
                    closure.add(candidate)
                    if len(closure) > degree:
                        return None
                    frontier.append(candidate)
        return frozenset(closure)

    # If the full automorphism group already has order |V|, it is the only
    # possible regular subgroup of that order.
    if len(automorphism_set) == degree:
        if semiregular(frozenset(automorphism_set)):
            return tuple(
                {vertices[i]: vertices[permutation[i]] for i in range(degree)}
                for permutation in elements
            )
        return None

    start = frozenset({identity})
    visited = {start}
    frontier_subgroups = [start]
    cursor = 0
    while cursor < len(frontier_subgroups):
        subgroup = frontier_subgroups[cursor]
        cursor += 1
        if len(subgroup) == degree:
            return tuple(
                {vertices[i]: vertices[permutation[i]] for i in range(degree)}
                for permutation in subgroup
            )

        for generator in elements:
            if generator in subgroup:
                continue
            candidate = generated_subgroup(subgroup, generator)
            if candidate is None or candidate in visited:
                continue
            if degree % len(candidate) != 0 or not semiregular(candidate):
                continue
            visited.add(candidate)
            if len(visited) > max_subgroups:
                raise SearchLimitExceeded(
                    f"subgroup count exceeds max_subgroups={max_subgroups}"
                )
            frontier_subgroups.append(candidate)

    return None
