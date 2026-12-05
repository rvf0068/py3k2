import networkx as nx

from py3k2 import bipartite_clique_graph


def test_triangle_incidence_graph():
    graph = nx.complete_graph(3)
    incidence = bipartite_clique_graph(graph)

    assert incidence.number_of_nodes() == 4
    assert incidence.number_of_edges() == 3
    assert nx.is_bipartite(incidence)
    assert sorted(dict(incidence.degree()).values()) == [1, 1, 1, 3]
