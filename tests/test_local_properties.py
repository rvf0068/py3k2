import networkx as nx

from py3k2 import is_locally_3k2


def test_empty_graph_is_vacuously_local():
    assert is_locally_3k2(nx.Graph())


def test_neighborhood_is_three_disjoint_edges():
    graph = nx.Graph()
    graph.add_node("center")
    for i in range(3):
        left, right = (f"a{i}", f"b{i}")
        graph.add_edges_from(
            [("center", left), ("center", right), (left, right)]
        )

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
