"""Reconstruct locally 3K2 graphs from cubic bipartite graphs."""

from __future__ import annotations

from collections import deque
from collections.abc import Hashable, Iterable
from itertools import combinations
from math import inf

import networkx as nx

from py3k2.bipartite_clique import bipartite_clique_graph
from py3k2.local_properties import is_locally_3k2


def girth(graph: nx.Graph) -> float:
    """Return the girth, or math.inf if the graph is acyclic.

    The implementation removes each edge in turn conceptually and searches
    for a shortest alternate path between its endpoints. It is deliberately
    straightforward and works for arbitrary finite simple undirected graphs.
    Its running time is roughly O(|E|(|V|+|E|)), suitable for the modest
    graphs targeted by the initial package.
    """
    if graph.is_directed() or graph.is_multigraph():
        raise TypeError("girth is defined here for simple undirected graphs")
    if nx.number_of_selfloops(graph):
        return 1

    best = inf
    for start, target in graph.edges:
        distances = {start: 0}
        queue = deque([start])
        while queue:
            vertex = queue.popleft()
            next_distance = distances[vertex] + 1
            if next_distance + 1 >= best:
                continue
            for neighbor in graph.neighbors(vertex):
                if (vertex == start and neighbor == target) or (
                    vertex == target and neighbor == start
                ):
                    continue
                if neighbor == target:
                    best = min(best, next_distance + 1)
                    queue.clear()
                    break
                if neighbor not in distances:
                    distances[neighbor] = next_distance
                    queue.append(neighbor)
    return best


def is_cubic_bipartite_girth_at_least_8(graph: nx.Graph) -> bool:
    """Test whether graph is bipartite, cubic, and has girth at least 8."""
    if graph.is_directed() or graph.is_multigraph() or nx.number_of_selfloops(graph):
        return False
    if graph.number_of_nodes() == 0:
        return False
    if any(degree != 3 for _, degree in graph.degree()):
        return False
    return nx.is_bipartite(graph) and girth(graph) >= 8


def _validated_parts(
    graph: nx.Graph,
    parts: tuple[Iterable[Hashable], Iterable[Hashable]] | None,
) -> tuple[set[Hashable], set[Hashable]]:
    if parts is None:
        coloring = nx.bipartite.color(graph)
        left = {vertex for vertex, color in coloring.items() if color == 0}
        right = set(graph) - left
        return left, right

    left, right = set(parts[0]), set(parts[1])
    if left & right or left | right != set(graph):
        raise ValueError("parts must be a disjoint partition of all graph vertices")
    if any(
        (u in left and v in left) or (u in right and v in right)
        for u, v in graph.edges
    ):
        raise ValueError("the supplied parts are not a bipartition")
    return left, right


def reconstruct_locally_3k2_graph(
    graph: nx.Graph,
    *,
    parts: tuple[Iterable[Hashable], Iterable[Hashable]] | None = None,
    verify: bool = True,
) -> nx.Graph:
    """Reconstruct G from a cubic bipartite graph B of girth at least 8.

    Given a bipartition X union Y, the reconstructed graph has vertex set X.
    Two vertices of X are adjacent exactly when they have a common neighbor
    in Y. Under the hypotheses, each y in Y determines a triangle, and the
    resulting graph is locally 3K2.

    Parameters
    ----------
    graph:
        A finite simple cubic bipartite graph with girth at least 8.
    parts:
        Optional explicit bipartition (X, Y). If omitted, NetworkX finds
        a two-coloring (also for disconnected bipartite graphs).
    verify:
        Check local 3K2 and the inverse incidence-graph correspondence.
    """
    if not is_cubic_bipartite_girth_at_least_8(graph):
        raise ValueError(
            "graph must be simple, cubic, bipartite, and have girth at least 8"
        )

    left, right = _validated_parts(graph, parts)
    reconstructed = nx.Graph()
    reconstructed.add_nodes_from(left)

    for center in right:
        neighbors = tuple(graph.neighbors(center))
        if len(neighbors) != 3:
            raise RuntimeError("cubic input unexpectedly has a non-cubic vertex")
        reconstructed.add_edges_from(combinations(neighbors, 2), witness=center)

    reconstructed.graph.update(
        reconstructed_from_cubic_bipartite=True,
        source_order=graph.number_of_nodes(),
        source_girth=girth(graph),
    )

    if verify:
        if not is_locally_3k2(reconstructed):
            raise RuntimeError("reconstruction did not produce a locally 3K2 graph")
        incidence = bipartite_clique_graph(reconstructed)
        if not nx.is_isomorphic(graph, incidence):
            raise RuntimeError("reconstruction failed the BK(G) isomorphism check")

    return reconstructed
