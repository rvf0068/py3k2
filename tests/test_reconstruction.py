import networkx as nx

from py3k2 import (
    bipartite_clique_graph,
    girth,
    is_cubic_bipartite_girth_at_least_8,
    is_locally_3k2,
    reconstruct_locally_3k2_graph,
)
from tests.helpers import kneser_graph_6_2


def test_girth():
    assert girth(nx.cycle_graph(8)) == 8
    assert girth(nx.complete_bipartite_graph(3, 3)) == 4
    assert girth(nx.path_graph(8)) == float("inf")


def test_reconstruction_from_bipartite_clique_graph():
    graph = kneser_graph_6_2()
    incidence = bipartite_clique_graph(graph)

    assert is_cubic_bipartite_girth_at_least_8(incidence)
    assert girth(incidence) >= 8

    reconstructed = reconstruct_locally_3k2_graph(incidence)
    assert is_locally_3k2(reconstructed)
    assert nx.is_isomorphic(graph, reconstructed)
    assert nx.is_isomorphic(incidence, bipartite_clique_graph(reconstructed))


def test_reconstruction_rejects_girth_too_small():
    graph = nx.complete_bipartite_graph(3, 3)
    assert not is_cubic_bipartite_girth_at_least_8(graph)
