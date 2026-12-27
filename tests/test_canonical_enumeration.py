import itertools

import networkx as nx
import pytest

from py3k2 import (
    EnumerationLimitExceeded,
    canonical_label,
    generate_cubic_bipartite_graphs_canonical,
    girth,
)


def _generated_group(generators, degree):
    identity = tuple(range(degree))
    seen = {identity}
    queue = [identity]
    inverses = []
    for permutation in generators:
        inverse = [0] * degree
        for source, target in enumerate(permutation):
            inverse[target] = source
        inverses.append(tuple(inverse))
    steps = (*generators, *inverses)
    for current in queue:
        for step in steps:
            product = tuple(step[current[index]] for index in range(degree))
            if product not in seen:
                seen.add(product)
                queue.append(product)
    return seen


def _graph_automorphism_group(graph, nodes):
    index = {vertex: position for position, vertex in enumerate(nodes)}
    matcher = nx.algorithms.isomorphism.GraphMatcher(graph, graph)
    return {
        tuple(index[mapping[vertex]] for vertex in nodes)
        for mapping in matcher.isomorphisms_iter()
    }


def _brute_connected_classes(n):
    derangements = [
        permutation
        for permutation in itertools.permutations(range(n))
        if all(permutation[i] != i for i in range(n))
    ]
    representatives = []
    for sigma in derangements:
        for tau in derangements:
            if sigma >= tau or any(sigma[i] == tau[i] for i in range(n)):
                continue
            graph = nx.Graph()
            left = [("x", i) for i in range(n)]
            right = [("y", i) for i in range(n)]
            graph.add_nodes_from(left + right)
            for i in range(n):
                graph.add_edges_from(
                    (
                        (left[i], right[i]),
                        (left[i], right[sigma[i]]),
                        (left[i], right[tau[i]]),
                    )
                )
            if not nx.is_connected(graph):
                continue
            if not any(nx.is_isomorphic(graph, old) for old in representatives):
                representatives.append(graph)
    return representatives


@pytest.mark.parametrize(("n", "expected_classes"), [(3, 1), (4, 1), (5, 2)])
def test_canonical_augmentation_matches_small_independent_census(
    n, expected_classes
):
    graphs = list(generate_cubic_bipartite_graphs_canonical(n, min_girth=4))
    brute = _brute_connected_classes(n)

    assert len(graphs) == expected_classes == len(brute)
    assert all(
        not nx.is_isomorphic(graphs[i], graphs[j])
        for i in range(len(graphs))
        for j in range(i)
    )
    assert all(nx.is_connected(graph) for graph in graphs)
    assert all(all(degree == 3 for _, degree in graph.degree()) for graph in graphs)


def test_full_automorphism_group_includes_bipartition_exchange():
    for graph, left, right in (
        (nx.cycle_graph(6), [0, 2, 4], [1, 3, 5]),
        (nx.path_graph(5), [0, 2, 4], [1, 3]),
    ):
        label = canonical_label(graph, (left, right), allow_part_swap=True)
        generated = _generated_group(
            label.automorphism_generators, len(label.input_order)
        )
        expected = _graph_automorphism_group(graph, list(label.input_order))
        assert generated == expected

    complete = nx.complete_bipartite_graph(3, 3)
    left = list(range(3))
    right = list(range(3, 6))
    first = canonical_label(complete, (left, right), allow_part_swap=True)
    second = canonical_label(complete, (right, left), allow_part_swap=True)
    assert first.code == second.code


def test_part_swap_canonicalization_rejects_disconnected_graphs():
    graph = nx.Graph()
    graph.add_edge(("x", 0), ("y", 0))
    graph.add_edge(("x", 1), ("y", 1))
    with pytest.raises(ValueError, match="connected"):
        canonical_label(
            graph,
            ([("x", 0), ("x", 1)], [("y", 0), ("y", 1)]),
            allow_part_swap=True,
        )


def test_moore_bound_prunes_below_order_30_for_girth_eight():
    assert list(generate_cubic_bipartite_graphs_canonical(14, min_girth=8)) == []
    assert list(generate_cubic_bipartite_graphs_canonical(15, min_girth=9)) == []


def test_order_30_girth_eight_enumeration_is_exact_and_unique():
    graphs = list(generate_cubic_bipartite_graphs_canonical(15, min_girth=8))

    assert len(graphs) == 1
    graph = graphs[0]
    assert graph.number_of_nodes() == 30
    assert graph.number_of_edges() == 45
    assert nx.is_connected(graph)
    assert nx.is_bipartite(graph)
    assert all(degree == 3 for _, degree in graph.degree())
    assert girth(graph) == 8
    assert graph.graph["canonical_enumeration_stats"] == {
        "pair_partitions_considered": 105,
        "permutations_per_partition": 6300,
        "completions_after_structural_pruning": 5664,
        "completions_with_girth_at_least_8": 16,
        "isomorphism_classes": 1,
    }


def test_moore_completion_budget_is_explicit():
    with pytest.raises(EnumerationLimitExceeded):
        list(
            generate_cubic_bipartite_graphs_canonical(
                15, min_girth=8, max_states=1
            )
        )


def test_generic_partial_state_budget_is_explicit():
    with pytest.raises(EnumerationLimitExceeded):
        list(
            generate_cubic_bipartite_graphs_canonical(
                5, min_girth=4, max_states=1
            )
        )

@pytest.mark.parametrize("n", [14, 15, 5])
@pytest.mark.parametrize("invalid", [0, -1, True, 1.5])
def test_canonical_search_budget_is_validated_on_every_search_path(n, invalid):
    with pytest.raises(ValueError, match="max_canonical_search_nodes"):
        list(
            generate_cubic_bipartite_graphs_canonical(
                n,
                min_girth=8 if n in (14, 15) else 4,
                max_canonical_search_nodes=invalid,
            )
        )
