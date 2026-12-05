"""Recognition routines for locally 3K2 graphs."""

from __future__ import annotations

import networkx as nx


def is_locally_3k2(graph: nx.Graph) -> bool:
    """Return whether every open neighborhood induces exactly three disjoint edges.

    The condition means that, for every vertex v, the graph induced by the
    neighbors of v is isomorphic to 3K2: it has six vertices and exactly
    three edges, with every vertex incident to one of those edges.

    Self-loops and parallel edges are excluded from the intended input model;
    this routine accepts simple NetworkX Graph instances.
    """
    if graph.is_directed() or graph.is_multigraph():
        raise TypeError("graph must be a simple undirected graph")

    for vertex in graph:
        neighborhood = graph.subgraph(graph.neighbors(vertex))
        if neighborhood.number_of_nodes() != 6:
            return False
        if neighborhood.number_of_edges() != 3:
            return False
        if any(degree != 1 for _, degree in neighborhood.degree()):
            return False
    return True
