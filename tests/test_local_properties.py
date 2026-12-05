from itertools import combinations

import networkx as nx

from py3k2 import is_locally_3k2


def kneser_graph_6_2() -> nx.Graph:
    """Return KG(6, 2), a 6-regular locally 3K2 graph."""
    vertices = list(combinations(range(6), 2))
    graph = nx.Graph()
    graph.add_nodes_from(vertices)

    for u, v in combinations(vertices, 2):
        if set(u).isdisjoint(v):
            graph.add_edge(u, v)

    return graph


def test_empty_graph_is_vacuously_local():
    assert is_locally_3k2(nx.Graph())


def test_kneser_graph_is_locally_3k2():
    graph = kneser_graph_6_2()

    assert graph.number_of_nodes() == 15
    assert graph.number_of_edges() == 45
    assert set(dict(graph.degree()).values()) == {6}
    assert is_locally_3k2(graph)


def test_wrong_neighborhood_size():
    graph = nx.star_graph(6)
    assert not is_locally_3k2(graph)


def test_not_three_disjoint_edges():
    graph = nx.Graph()
    neighbors = range(6)
    graph.add_edges_from(("center", v) for v in neighbors)
    graph.add_edges_from([(0, 1), (1, 2), (3, 4)])
    assert not is_locally_3k2(graph)
