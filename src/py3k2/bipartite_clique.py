"""Construction of the bipartite clique graph BK(G)."""

from __future__ import annotations

from collections.abc import Hashable

import networkx as nx


def bipartite_clique_graph(graph: nx.Graph) -> nx.Graph:
    """Construct the incidence graph of vertices and maximal cliques of G.

    The two parts are tagged as ("vertex", v) and ("clique", i). A vertex
    node is adjacent to a clique node exactly when the original vertex
    belongs to that maximal clique. For a locally 3K2 graph, all maximal
    cliques are triangles, so this is the bipartite clique graph used in the
    locally-3K2 setting.
    """
    if graph.is_directed() or graph.is_multigraph():
        raise TypeError("graph must be a simple undirected graph")

    result = nx.Graph()
    vertex_nodes: dict[Hashable, tuple[str, Hashable]] = {}
    for vertex in graph:
        tagged = ("vertex", vertex)
        vertex_nodes[vertex] = tagged
        result.add_node(tagged, bipartite=0, original=vertex)

    cliques = list(nx.find_cliques(graph))
    for index, clique in enumerate(cliques):
        clique_node = ("clique", index)
        result.add_node(
            clique_node,
            bipartite=1,
            clique=frozenset(clique),
        )
        result.add_edges_from((vertex_nodes[v], clique_node) for v in clique)

    result.graph["construction"] = "bipartite clique graph BK(G)"
    return result
