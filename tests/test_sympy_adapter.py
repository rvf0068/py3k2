import pytest

pytest.importorskip("sympy")
from sympy.combinatorics import Permutation, PermutationGroup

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
