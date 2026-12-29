import pytest

from py3k2 import (
    analyze_cayley_candidate,
    cyclic_group,
    is_locally_3k2,
    pgl2_7_type2_example,
    type2_cayley_generators,
)


def test_type2_cayley_generator_formula():
    group = cyclic_group(7)

    generators = type2_cayley_generators(group, 1, 2)

    assert generators == (1, 6, 2, 5, 1, 6)


def test_type2_cayley_generators_reject_elements_outside_group():
    group = cyclic_group(7)

    with pytest.raises(ValueError, match="belong to the group"):
        type2_cayley_generators(group, 1, 7)


def test_pgl2_7_type2_example_and_bipartite_clique_girth():
    group, generators, graph = pgl2_7_type2_example()

    assert len(group) == 336
    assert len(set(generators)) == 6
    assert group.is_generating_set(generators)
    assert {group.inverse(s) for s in generators} == set(generators)
    assert graph.number_of_nodes() == 336
    assert graph.number_of_edges() == 1008
    assert is_locally_3k2(graph)

    analysis = analyze_cayley_candidate(group, generators)
    assert analysis.generates_group
    assert analysis.locally_3k2
    assert analysis.bk_graph is not None
    assert analysis.bk_graph.number_of_nodes() == 672
    assert analysis.bk_graph.number_of_edges() == 1008
    assert set(dict(analysis.bk_graph.degree()).values()) == {3}
    assert analysis.bk_girth == 12


def test_cayley_analysis_omits_bk_when_graph_is_not_locally_3k2():
    group = cyclic_group(7)

    analysis = analyze_cayley_candidate(group, [1, 6])

    assert analysis.generates_group
    assert not analysis.locally_3k2
    assert analysis.bk_graph is None
    assert analysis.bk_girth is None



def test_cayley_analysis_preserves_repeated_input_generators():
    group = cyclic_group(7)
    supplied = (1, 6, 1, 6)

    analysis = analyze_cayley_candidate(group, supplied)

    assert analysis.generators == supplied
