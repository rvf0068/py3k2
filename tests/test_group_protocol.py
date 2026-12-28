from py3k2 import cayley_graph, cyclic_group, generates_group, is_generating_set


def test_group_protocol_accepts_existing_finite_group():
    group = cyclic_group(8)

    assert generates_group(group, [1])
    assert not generates_group(group, [2])
    assert is_generating_set(group, [1])
    assert cayley_graph(group, [1, 7]).number_of_nodes() == 8
