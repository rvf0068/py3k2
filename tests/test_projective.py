import pytest

from py3k2 import GroupConstructionLimit, projective_linear_group


@pytest.mark.parametrize(
    ("prime", "expected_order"),
    [(2, 6), (3, 24), (5, 120), (7, 336)],
)
def test_projective_linear_group_order(prime, expected_order):
    group = projective_linear_group(prime)

    assert len(group) == expected_order
    assert group.name == f"PGL(2,{prime})"
    assert not group.is_abelian()


@pytest.mark.parametrize("value", [0, 1, 4, 9, -3, True])
def test_projective_linear_group_rejects_nonprime(value):
    with pytest.raises(ValueError, match="prime"):
        projective_linear_group(value)


def test_projective_linear_group_respects_order_limit():
    with pytest.raises(GroupConstructionLimit):
        projective_linear_group(7, max_order=335)


def test_projective_linear_group_uses_projective_line_permutations():
    group = projective_linear_group(7)

    assert all(
        isinstance(element, tuple)
        and len(element) == 8
        and set(element) == set(range(8))
        for element in group.elements
    )
