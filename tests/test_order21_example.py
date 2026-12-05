from py3k2 import (
    automorphisms,
    bipartite_clique_graph,
    find_regular_automorphism_subgroup,
    girth,
    is_locally_3k2,
    is_regular_action,
    thesis_order21_example,
)


def test_order21_thesis_example():
    group, generators, graph = thesis_order21_example()

    assert len(group) == 21
    assert len(generators) == 6
    assert group.is_generating_set(generators)
    assert {group.inverse(s) for s in generators} == set(generators)
    assert is_locally_3k2(graph)
    assert graph.number_of_nodes() == 21
    assert graph.number_of_edges() == 63


def test_order21_bipartite_clique_graph_is_not_cayley():
    _, _, graph = thesis_order21_example()
    incidence = bipartite_clique_graph(graph)

    assert incidence.number_of_nodes() == 42
    assert incidence.number_of_edges() == 63
    assert set(dict(incidence.degree()).values()) == {3}
    assert girth(incidence) == 8

    # The exhaustive NetworkX automorphism iterator returns all 42
    # automorphisms. Since this group is not transitive, it is not regular.
    aut_group = list(automorphisms(incidence))
    assert len(aut_group) == 42
    assert not is_regular_action(aut_group, incidence, graph=incidence)
    assert find_regular_automorphism_subgroup(incidence) is None
