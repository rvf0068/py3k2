"""Construction of the bipartite clique graph BK(G)."""

from __future__ import annotations

from collections.abc import Hashable

import networkx as nx


def bipartite_clique_graph(graph: nx.Graph) -> nx.Graph:
    """Construct BK(G), with original vertices and maximal cliques as its parts.

    Vertices in the first part are tagged as ("vertex", v); vertices in the
    second part are tagged as ("clique", i). A vertex is adjacent to a clique
    node precisely when it belongs to that maximal clique.

    The tags keep the two parts disjoint even when user vertex labels are
    themselves tuples or strings that resemble internal labels.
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
        result.add_node(clique_node, bipartite=1, clique=frozenset(clique))
        result.add_edges_from((vertex_nodes[v], clique_node) for v in clique)

    result.graph["construction"] = "bipartite clique graph BK(G)"
    return result
