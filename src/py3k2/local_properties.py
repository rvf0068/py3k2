"""Recognition routines for locally 3K2 graphs."""

from __future__ import annotations

import networkx as nx


def is_locally_3k2(graph: nx.Graph) -> bool:
    """Return whether every open neighborhood induces exactly 3K2.

    Thus every vertex has six neighbors, and the induced subgraph on those
    neighbors is a matching with exactly three edges. The empty graph is
    accepted vacuously. Directed graphs, multigraphs, and graphs with loops
    are outside the simple-graph model and are rejected.
    """
    if graph.is_directed() or graph.is_multigraph():
        raise TypeError("graph must be a simple undirected graph")
    if nx.number_of_selfloops(graph):
        return False

    for vertex in graph:
        neighborhood = graph.subgraph(graph.neighbors(vertex))
        if neighborhood.number_of_nodes() != 6:
            return False
        if neighborhood.number_of_edges() != 3:
            return False
        if any(degree != 1 for _, degree in neighborhood.degree()):
            return False
    return True
