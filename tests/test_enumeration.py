import networkx as nx
import pytest

from py3k2 import EnumerationLimitExceeded, generate_cubic_bipartite_graphs, girth


def test_generator_finds_k33_when_girth_four_is_allowed():
    graphs = list(generate_cubic_bipartite_graphs(3, min_girth=4))
    assert len(graphs) == 1
    graph = graphs[0]
    assert graph.number_of_nodes() == 6
    assert graph.number_of_edges() == 9
    assert nx.is_bipartite(graph)
    assert all(degree == 3 for _, degree in graph.degree())
    assert girth(graph) == 4


def test_no_order_six_graph_has_girth_eight():
    assert list(generate_cubic_bipartite_graphs(3, min_girth=8)) == []


def test_generator_limit_is_explicit():
    with pytest.raises(EnumerationLimitExceeded):
        list(generate_cubic_bipartite_graphs(4, max_candidates=0))


def test_isomorphism_reduction_for_k33():
    graphs = list(
        generate_cubic_bipartite_graphs(3, min_girth=4, up_to_isomorphism=True)
    )
    assert len(graphs) == 1