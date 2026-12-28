import importlib

import pytest

sympy_combinatorics = pytest.importorskip("sympy.combinatorics")
Permutation = sympy_combinatorics.Permutation
PermutationGroup = sympy_combinatorics.PermutationGroup

from py3k2 import (
    GroupEnumerationLimit,
    SymPyPermutationGroup,
    cayley_graph,
    is_generating_set,
)


def symmetric_group_3():
    return PermutationGroup(
        [
            Permutation(0, 1, size=3),
            Permutation(0, 1, 2, size=3),
        ]
    )


def test_sympy_adapter_operations_and_cayley_graph():
    group = SymPyPermutationGroup(symmetric_group_3())
    transposition = Permutation(0, 1, size=3)
    cycle = Permutation(0, 1, 2, size=3)

    assert len(group) == 6
    assert group.group_order == 6
    assert group.identity in group
    assert transposition in group
    assert group.multiply(cycle, cycle ** -1) == group.identity
    assert group.inverse(transposition) == transposition
    assert len(group.elements) == 6
    assert is_generating_set(group, [transposition, cycle])

    graph = cayley_graph(group, [transposition, cycle, cycle ** -1])
    assert graph.number_of_nodes() == 6
    assert graph.number_of_edges() == 9


def test_sympy_adapter_uses_py3k2_composition_order():
    group = SymPyPermutationGroup(symmetric_group_3())
    transposition = Permutation(0, 1, size=3)
    cycle = Permutation(0, 1, 2, size=3)

    product = group.multiply(transposition, cycle)
    expected = Permutation([transposition(cycle(point)) for point in range(3)])

    assert product == expected
    assert product != group.multiply(cycle, transposition)

    graph = cayley_graph(group, [cycle], directed=True)
    assert graph.has_edge(transposition, product)


def test_sympy_adapter_normalizes_trailing_fixed_points():
    group = SymPyPermutationGroup(symmetric_group_3())
    transposition = Permutation(0, 1, size=3)
    cycle = Permutation(0, 1, 2, size=3)
    extended_transposition = Permutation(0, 1, size=4)
    extended_cycle = Permutation(0, 1, 2, size=4)

    assert extended_transposition in group
    assert extended_cycle in group
    assert group.multiply(extended_transposition, extended_cycle) == (
        group.multiply(transposition, cycle)
    )
    assert group.multiply(extended_transposition, extended_cycle).size == 3
    assert group.inverse(extended_transposition).size == 3

    graph = cayley_graph(group, [extended_cycle], directed=True)
    assert graph.number_of_nodes() == len(group)


def test_undirected_cayley_graph_normalizes_extended_inverse_generators():
    group = SymPyPermutationGroup(symmetric_group_3())
    extended_cycle = Permutation(0, 1, 2, size=4)
    extended_inverse = extended_cycle ** -1

    graph = cayley_graph(group, [extended_cycle, extended_inverse])

    assert graph.number_of_nodes() == len(group)
    assert graph.number_of_edges() == 6
    assert graph.graph["generators"] == (
        group.normalize_element(extended_cycle),
        group.normalize_element(extended_inverse),
    )


def test_undirected_cayley_graph_rejects_extended_identity():
    group = SymPyPermutationGroup(symmetric_group_3())
    extended_identity = Permutation(size=4)

    with pytest.raises(ValueError, match="identity"):
        cayley_graph(group, [extended_identity])


def test_sympy_adapter_rejects_nonmembers():
    group = SymPyPermutationGroup(symmetric_group_3())
    outside = Permutation(0, 3, size=4)

    assert outside not in group
    with pytest.raises(ValueError, match="belong"):
        group.multiply(group.identity, outside)


def test_sympy_adapter_enumeration_limit():
    group = SymPyPermutationGroup(symmetric_group_3(), max_order=5)

    assert len(group) == 6
    with pytest.raises(GroupEnumerationLimit, match="exceeds"):
        _ = group.elements
