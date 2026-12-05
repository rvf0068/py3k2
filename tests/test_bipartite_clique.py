import networkx as nx

from py3k2 import bipartite_clique_graph
from tests.helpers import kneser_graph_6_2


def test_triangle_incidence_graph():
    graph = nx.complete_graph(3)
    incidence = bipartite_clique_graph(graph)

    assert incidence.number_of_nodes() == 4
    assert incidence.number_of_edges() == 3
    assert nx.is_bipartite(incidence)
    assert sorted(dict(incidence.degree()).values()) == [1, 1, 1, 3]


def test_bipartite_clique_graph_of_locally_3k2_graph_is_cubic():
    incidence = bipartite_clique_graph(kneser_graph_6_2())
    assert incidence.number_of_nodes() == 30
    assert incidence.number_of_edges() == 45
    assert nx.is_bipartite(incidence)
    assert set(dict(incidence.degree()).values()) == {3}
