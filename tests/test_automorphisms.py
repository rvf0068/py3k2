import networkx as nx
import pytest

from py3k2 import (
    SearchLimitExceeded,
    automorphisms,
    find_regular_automorphism_subgroup,
    is_automorphism,
    is_regular_action,
)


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


def test_find_regular_subgroup_of_cycle_automorphisms():
    graph = nx.cycle_graph(5)
    subgroup = find_regular_automorphism_subgroup(graph)

    assert subgroup is not None
    assert len(subgroup) == 5
    assert is_regular_action(subgroup, graph, graph=graph)


def test_regular_subgroup_search_reports_resource_limit():
    with pytest.raises(SearchLimitExceeded):
        find_regular_automorphism_subgroup(
            nx.cycle_graph(5),
            max_automorphisms=2,
        )
