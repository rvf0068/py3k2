import itertools

import networkx as nx
import pytest

from py3k2.canonical import CanonicalSearchLimit, canonical_label


def _cycle_bipartite(n=3):
    left = [("L", i) for i in range(n)]
    right = [("R", i) for i in range(n)]
    graph = nx.Graph()
    graph.add_nodes_from(left + right)
    for i in range(n):
        graph.add_edge(left[i], right[i])
        graph.add_edge(left[i], right[(i - 1) % n])
    return graph, left, right


def _generated_group(generators, degree):
    identity = tuple(range(degree))
    seen = {identity}
    queue = [identity]
    inverses = []
    for permutation in generators:
        inverse = [0] * degree
        for i, image in enumerate(permutation):
            inverse[image] = i
        inverses.append(tuple(inverse))
    steps = tuple(generators) + tuple(inverses)
    for current in queue:
        for step in steps:
            product = tuple(step[current[i]] for i in range(degree))
            if product not in seen:
                seen.add(product)
                queue.append(product)
    return seen


def _brute_side_preserving_automorphisms(graph, left, right):
    nodes = list(graph)
    index = {vertex: i for i, vertex in enumerate(nodes)}
    edges = {tuple(sorted((index[u], index[v]))) for u, v in graph.edges}
    result = set()
    for left_perm in itertools.permutations(left):
        for right_perm in itertools.permutations(right):
            mapping = dict(zip(left + right, left_perm + right_perm, strict=True))
            permutation = tuple(index[mapping[v]] for v in nodes)
            image_edges = {
                tuple(sorted((permutation[i], permutation[j]))) for i, j in edges
            }
            if image_edges == edges:
                result.add(permutation)
    return result


def _three_by_three_graph(mask):
    left = [("L", i) for i in range(3)]
    right = [("R", i) for i in range(3)]
    graph = nx.Graph()
    graph.add_nodes_from(left + right)
    for i in range(3):
        for j in range(3):
            if mask & (1 << (3 * i + j)):
                graph.add_edge(left[i], right[j])
    return graph, left, right


def _minimum_side_preserving_code(graph, left, right):
    """Brute-force minimum adjacency code for small bipartite graphs."""
    best = None
    for left_order in itertools.permutations(left):
        for right_order in itertools.permutations(right):
            order = left_order + right_order
            code = (len(left),) + tuple(
                int(graph.has_edge(order[i], order[j]))
                for i in range(len(order))
                for j in range(i + 1, len(order))
            )
            if best is None or code < best:
                best = code
    return best


def test_canonical_code_is_invariant_under_part_preserving_relabeling():
    graph, left, right = _cycle_bipartite(4)
    left_permutation = [2, 0, 3, 1]
    right_permutation = [1, 3, 0, 2]
    relabeling = {
        **{left[i]: ("L", left_permutation[i]) for i in range(4)},
        **{right[i]: ("R", right_permutation[i]) for i in range(4)},
    }
    relabeled = nx.relabel_nodes(graph, relabeling)
    other_left = [("L", i) for i in range(4)]
    other_right = [("R", i) for i in range(4)]

    original = canonical_label(graph, (left, right))
    transformed = canonical_label(relabeled, (other_left, other_right))

    assert original.code == transformed.code
    assert set(original.order[:4]) == set(left)
    assert set(original.order[4:]) == set(right)



def test_refinement_code_is_invariant_for_review_counterexample():
    # Copilot's 4+4 example where ordered refinement cells do not yield
    # the absolute minimum over all 4!^2 side-preserving vertex orders.
    left = [("L", i) for i in range(4)]
    right = [("R", i) for i in range(4)]
    graph = nx.Graph()
    graph.add_nodes_from(left + right)
    graph.add_edges_from(
        [
            (left[0], right[0]),
            (left[0], right[1]),
            (left[0], right[3]),
            *((left[1], vertex) for vertex in right),
            (left[2], right[0]),
            (left[2], right[3]),
            (left[3], right[2]),
        ]
    )

    expected = canonical_label(graph, (left, right)).code
    relabelings = [
        ([2, 0, 3, 1], [1, 3, 0, 2]),
        ([1, 3, 0, 2], [2, 0, 3, 1]),
        ([3, 2, 1, 0], [1, 0, 3, 2]),
    ]
    for left_permutation, right_permutation in relabelings:
        mapping = {
            **{left[i]: ("L", left_permutation[i]) for i in range(4)},
            **{right[i]: ("R", right_permutation[i]) for i in range(4)},
        }
        relabeled = nx.relabel_nodes(graph, mapping)
        other_left = [("L", i) for i in range(4)]
        other_right = [("R", i) for i in range(4)]
        assert canonical_label(relabeled, (other_left, other_right)).code == expected


def test_canonical_codes_separate_all_side_preserving_three_by_three_classes():
    # Use an independent brute-force side-preserving code as the reference
    # equivalence relation. Unrestricted nx.is_isomorphic would also identify
    # graphs related only by exchanging the two bipartition classes.
    reference_to_canonical = {}
    canonical_to_reference = {}
    for mask in range(1 << 9):
        graph, left, right = _three_by_three_graph(mask)
        reference = _minimum_side_preserving_code(graph, left, right)
        code = canonical_label(graph, (left, right)).code

        if reference in reference_to_canonical:
            assert reference_to_canonical[reference] == code
        else:
            reference_to_canonical[reference] = code

        if code in canonical_to_reference:
            assert canonical_to_reference[code] == reference
        else:
            canonical_to_reference[code] = reference

    assert len(reference_to_canonical) == 36
    assert len(canonical_to_reference) == 36


def test_generators_generate_the_full_side_preserving_automorphism_group():
    graph, left, right = _cycle_bipartite()
    result = canonical_label(graph, (left, right))
    generated = _generated_group(
        result.automorphism_generators, len(result.input_order)
    )
    expected = _brute_side_preserving_automorphisms(graph, left, right)

    assert generated == expected


def test_automorphism_generators_are_complete_for_all_three_by_three_graphs():
    for mask in range(1 << 9):
        graph, left, right = _three_by_three_graph(mask)
        result = canonical_label(graph, (left, right))
        generated = _generated_group(
            result.automorphism_generators, len(result.input_order)
        )
        expected = _brute_side_preserving_automorphisms(graph, left, right)
        assert generated == expected, f"incorrect automorphism generators: mask={mask}"


def test_true_twin_pruning_handles_large_isolated_vertex_classes():
    n = 15
    left = [("L", i) for i in range(n)]
    right = [("R", i) for i in range(n)]
    graph = nx.Graph()
    graph.add_nodes_from(left + right)
    graph.add_edge(left[0], right[0])

    result = canonical_label(graph, (left, right))

    assert result.search_nodes < 100
    assert len(result.automorphism_generators) >= 2 * (n - 2)


def test_search_budget_raises_instead_of_returning_partial_result():
    graph, left, right = _cycle_bipartite()
    with pytest.raises(CanonicalSearchLimit):
        canonical_label(graph, (left, right), max_search_nodes=1)


def test_invalid_bipartition_is_rejected():
    graph, left, right = _cycle_bipartite()
    invalid_left = [right[0], *left[1:]]
    invalid_right = [left[0], *right[1:]]
    with pytest.raises(ValueError, match="bipartition"):
        canonical_label(graph, (invalid_left, invalid_right))
