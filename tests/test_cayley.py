import networkx as nx
import pytest

from py3k2 import (
    cayley_graph,
    cyclic_group,
    is_generating_set,
    is_regular_action,
    left_regular_action,
)


def test_cayley_graph_of_cyclic_group():
    group = cyclic_group(5)
    generators = [1, 4]
    graph = cayley_graph(group, generators)

    assert graph.number_of_nodes() == 5
    assert graph.number_of_edges() == 5
    assert nx.is_isomorphic(graph, nx.cycle_graph(5))
    assert is_generating_set(group, generators)


def test_nongenerating_set_gives_disconnected_cayley_graph():
    group = cyclic_group(8)
    graph = cayley_graph(group, [2, 6])
    assert not nx.is_connected(graph)
    assert nx.number_connected_components(graph) == 2


def test_undirected_graph_requires_inverse_closed_set():
    group = cyclic_group(5)
    with pytest.raises(ValueError, match="inverse-closed"):
        cayley_graph(group, [1])


def test_left_regular_action_is_regular_automorphism_group():
    group = cyclic_group(5)
    graph = cayley_graph(group, [1, 4])
    action = left_regular_action(group)
    assert is_regular_action(action, graph, graph=graph)
