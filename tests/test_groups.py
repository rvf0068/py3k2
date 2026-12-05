import pytest

from py3k2 import FiniteGroup, cyclic_group, direct_product, semidirect_product


def test_cyclic_group_operations():
    group = cyclic_group(8)
    assert len(group) == 8
    assert group.identity == 0
    assert group.multiply(5, 6) == 3
    assert group.inverse(3) == 5
    assert group.element_order(2) == 4
    assert group.is_abelian()
    assert group.is_generating_set([1])
    assert not group.is_generating_set([2])


def test_direct_product():
    group = direct_product(cyclic_group(2), cyclic_group(3))
    assert len(group) == 6
    assert group.is_abelian()
    assert group.identity == (0, 0)


def test_semidirect_product_order_21():
    c7 = cyclic_group(7)
    c3 = cyclic_group(3)
    group = semidirect_product(c7, c3, lambda h, n: (pow(2, h, 7) * n) % 7)

    assert len(group) == 21
    assert not group.is_abelian()
    assert group.element_order((1, 0)) == 7
    assert group.element_order((0, 1)) == 3


def test_reject_invalid_semidirect_action():
    c5 = cyclic_group(5)
    c2 = cyclic_group(2)
    with pytest.raises(ValueError, match="action"):
        semidirect_product(c5, c2, lambda h, n: (2 * n) % 5)


def test_reject_operation_without_two_sided_identity():
    with pytest.raises(ValueError, match="identity"):
        FiniteGroup((0, 1, 2), lambda a, b: (a - b) % 3, 0)



def test_permutation_group_from_generators():
    from py3k2 import permutation_group

    transposition = (1, 0, 2)
    cycle = (1, 2, 0)
    group = permutation_group([transposition, cycle])

    assert len(group) == 6
    assert not group.is_abelian()
    assert group.element_order(transposition) == 2
    assert group.element_order(cycle) == 3


def test_permutation_group_order_limit():
    from py3k2 import GroupConstructionLimit, permutation_group

    with pytest.raises(GroupConstructionLimit):
        permutation_group([(1, 0, 2), (1, 2, 0)], max_order=5)
