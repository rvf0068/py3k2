import networkx as nx

from py3k2 import automorphisms, is_automorphism, is_regular_action


def test_iterate_cycle_automorphisms():
    graph = nx.cycle_graph(5)
    all_automorphisms = list(automorphisms(graph))
    assert len(all_automorphisms) == 10
    assert all(is_automorphism(graph, mapping) for mapping in all_automorphisms)


def test_regular_action_rejects_non_group_or_nonregular_set():
    points = (0, 1, 2)
    identity = {0: 0, 1: 1, 2: 2}
    transposition = {0: 1, 1: 0, 2: 2}
    assert not is_regular_action([identity, transposition], points)

    rotation = {0: 1, 1: 2, 2: 0}
    rotation_squared = {0: 2, 1: 0, 2: 1}
    assert is_regular_action([identity, rotation, rotation_squared], points)
