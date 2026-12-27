"""Exact canonical augmentation for connected cubic bipartite graphs."""
from __future__ import annotations

from collections import deque
from itertools import combinations, permutations

import networkx as nx

from py3k2.canonical import canonical_label
from py3k2.enumeration import EnumerationLimitExceeded


def _permutation_steps(generators, degree):
    inverses = []
    for permutation in generators:
        inverse = [0] * degree
        for source, target in enumerate(permutation):
            inverse[target] = source
        inverses.append(tuple(inverse))
    return (*generators, *inverses)


def _vertex_orbits(candidates, generators, degree):
    remaining = set(candidates)
    steps = _permutation_steps(generators, degree)
    orbits = []
    while remaining:
        seed = min(remaining)
        orbit = {seed}
        queue = deque([seed])
        while queue:
            vertex = queue.popleft()
            for permutation in steps:
                image = permutation[vertex]
                if image in remaining and image not in orbit:
                    orbit.add(image)
                    queue.append(image)
        remaining.difference_update(orbit)
        orbits.append(orbit)
    return orbits


def _edge_orbits(candidates, generators, degree):
    remaining = set(candidates)
    steps = _permutation_steps(generators, degree)
    orbits = []
    while remaining:
        seed = min(remaining)
        orbit = {seed}
        queue = deque([seed])
        while queue:
            u, v = queue.popleft()
            for permutation in steps:
                image = tuple(sorted((permutation[u], permutation[v])))
                if image in remaining and image not in orbit:
                    orbit.add(image)
                    queue.append(image)
        remaining.difference_update(orbit)
        orbits.append(orbit)
    return orbits


def _canonical_deletion_orbit(graph, label):
    """Return a canonical orbit of deletions preserving connectedness."""
    bridges = {frozenset(edge) for edge in nx.bridges(graph)}
    index = {vertex: i for i, vertex in enumerate(label.input_order)}
    position = {vertex: i for i, vertex in enumerate(label.order)}
    admissible = []
    for u, v in graph.edges:
        if (
            frozenset((u, v)) not in bridges
            or graph.degree(u) == 1
            or graph.degree(v) == 1
        ):
            admissible.append(tuple(sorted((index[u], index[v]))))
    if not admissible:
        raise RuntimeError("a connected nontrivial graph has no admissible deletion")

    signatures = []
    edge_sets = []
    for orbit in _edge_orbits(
        admissible, label.automorphism_generators, len(index)
    ):
        signature = tuple(
            sorted(
                tuple(
                    sorted(
                        (
                            position[label.input_order[u]],
                            position[label.input_order[v]],
                        )
                    )
                )
                for u, v in orbit
            )
        )
        signatures.append(signature)
        edge_sets.append(
            {
                frozenset((label.input_order[u], label.input_order[v]))
                for u, v in orbit
            }
        )
    return edge_sets[max(range(len(signatures)), key=signatures.__getitem__)]


def _valid_edge_additions(graph, left, right, min_girth):
    candidates = []
    for u in left:
        if graph.degree(u) >= 3:
            continue
        distances = nx.single_source_shortest_path_length(graph, u)
        for v in right:
            if graph.degree(v) < 3 and not graph.has_edge(u, v):
                if distances[v] >= min_girth - 1:
                    candidates.append((u, v))
    return candidates


def _pairings(items):
    """Yield all perfect pairings of a small even-sized tuple."""
    if not items:
        yield ()
        return
    first = items[0]
    for index in range(1, len(items)):
        second = items[index]
        rest = items[1:index] + items[index + 1 :]
        for tail in _pairings(rest):
            yield ((first, second),) + tail


def _cycle_lengths(permutation):
    seen = set()
    lengths = []
    for start in range(len(permutation)):
        if start in seen:
            continue
        vertex = start
        length = 0
        while vertex not in seen:
            seen.add(vertex)
            length += 1
            vertex = permutation[vertex]
        lengths.append(length)
    return tuple(lengths)


def _moore_edge_tree(right_pairs):
    """Build the fixed edge-rooted Moore tree with 30 vertices."""
    left = [("x", i) for i in range(15)]
    right = [("y", i) for i in range(15)]
    graph = nx.Graph()
    graph.add_nodes_from(left)
    graph.add_nodes_from(right)
    graph.add_edge(left[0], right[0])
    graph.add_edges_from((left[0], right[i]) for i in (1, 2))
    graph.add_edges_from((left[i], right[0]) for i in (1, 2))
    graph.add_edges_from(
        (left[3 + 2 * parent + child], right[1 + parent])
        for parent in range(2)
        for child in range(2)
    )
    graph.add_edges_from(
        (left[1 + parent], right[3 + 2 * parent + child])
        for parent in range(2)
        for child in range(2)
    )
    graph.add_edges_from(
        (left[3 + parent], right[7 + outer])
        for parent, pair in enumerate(right_pairs)
        for outer in pair
    )
    graph.add_edges_from(
        (left[7 + 2 * parent + child], right[3 + parent])
        for parent in range(4)
        for child in range(2)
    )
    return graph, left, right


def _has_cycle_below_8(graph):
    """Test for 4- or 6-cycles using common-neighbor bitsets.

    The graph is bipartite. A 4-cycle is two common neighbors of a pair of
    left vertices. Once 4-cycles are excluded, a 6-cycle is a triple of left
    vertices whose three pairs have three distinct common right neighbors.
    """
    left = [vertex for vertex in graph if vertex[0] == "x"]
    right_index = {
        vertex: index
        for index, vertex in enumerate(
            vertex for vertex in graph if vertex[0] == "y"
        )
    }
    neighbor_masks = [
        sum(1 << right_index[neighbor] for neighbor in graph.neighbors(vertex))
        for vertex in left
    ]
    common = {}
    for i, j in combinations(range(len(left)), 2):
        mask = neighbor_masks[i] & neighbor_masks[j]
        if mask.bit_count() > 1:
            return True
        common[i, j] = mask
    for i, j, k in combinations(range(len(left)), 3):
        ij = common[i, j]
        jk = common[j, k]
        ik = common[i, k]
        if ij and jk and ik and ij != jk and jk != ik and ij != ik:
            return True
    return False


def _generate_order_30_girth_8(
    *, max_states, max_canonical_search_nodes
):
    """Enumerate all Moore-tree completions for the cubic 8-cage case."""
    left_pairs = ((0, 1), (2, 3), (4, 5), (6, 7))
    left_group = [index // 2 for index in range(8)]
    left_pair_sets = {frozenset(pair) for pair in left_pairs}
    permutations_8 = tuple(
        permutation
        for permutation in permutations(range(8))
        if min(_cycle_lengths(permutation)) >= 4
    )

    classes = {}
    examined = 0
    passed_girth = 0
    for right_pairs in _pairings(tuple(range(8))):
        right_pair_sets = {frozenset(pair) for pair in right_pairs}
        if right_pair_sets & left_pair_sets:
            continue
        right_group = [0] * 8
        for group, (first, second) in enumerate(right_pairs):
            right_group[first] = group
            right_group[second] = group
        tree, left, right = _moore_edge_tree(right_pairs)

        for permutation in permutations_8:
            inverse = [0] * 8
            for source, target in enumerate(permutation):
                inverse[target] = source

            if any(
                right_group[index] == right_group[permutation[index]]
                for index in range(8)
            ):
                continue
            if any(
                left_group[index] == left_group[inverse[index]]
                for index in range(8)
            ):
                continue
            bad_six_cycle = False
            for first, second in left_pairs:
                first_neighbors = (first, permutation[first])
                second_neighbors = (second, permutation[second])
                if any(
                    right_group[u] == right_group[v]
                    for u in first_neighbors
                    for v in second_neighbors
                ):
                    bad_six_cycle = True
                    break
            if bad_six_cycle:
                continue

            examined += 1
            if max_states is not None and examined > max_states:
                raise EnumerationLimitExceeded(
                    f"Moore-tree completion exceeded {max_states} candidates"
                )
            graph = tree.copy()
            graph.add_edges_from(
                (left[7 + index], right[7 + index]) for index in range(8)
            )
            graph.add_edges_from(
                (left[7 + index], right[7 + permutation[index]])
                for index in range(8)
            )
            if _has_cycle_below_8(graph):
                continue
            passed_girth += 1
            label = canonical_label(
                graph,
                (left, right),
                max_search_nodes=max_canonical_search_nodes,
                allow_part_swap=True,
            )
            classes.setdefault(label.code, graph)

    stats = {
        "pair_partitions_considered": 105,
        "permutations_per_partition": len(permutations_8),
        "completions_after_structural_pruning": examined,
        "completions_with_girth_at_least_8": passed_girth,
        "isomorphism_classes": len(classes),
    }
    for graph in classes.values():
        graph.graph["canonical_enumeration_stats"] = stats
        yield graph


def generate_cubic_bipartite_graphs_canonical(
    n,
    *,
    min_girth=8,
    max_states=None,
    max_canonical_search_nodes=None,
):
    """Generate connected cubic bipartite graphs up to isomorphism.

    The generic generator starts with K2 and recursively adds either an edge
    between existing opposite-side vertices or a new leaf. Parent extensions
    are considered modulo the full automorphism group, including exchange of
    the bipartition classes. A child is retained only when its new edge lies
    in its canonical orbit of admissible deletions: non-bridge edges, or
    bridge edges incident with a leaf. This is the canonical construction-path
    criterion.

    The Moore bound for a cubic bipartite graph of girth at least 2k is
    2**k - 1 vertices in each part. Thus for girth at least 8, the first
    possible order is 30. At equality (n == 15), a specialized complete
    Moore-tree search enumerates the rooted completions directly and then
    canonicalizes them. It examines 5,664 structurally admissible completions,
    of which 16 pass the exact girth test and form one isomorphism class.

    This function enumerates connected graphs. At the order-30, girth-8
    threshold every graph is necessarily connected, since each component
    would itself need at least 30 vertices. For larger orders, disconnected
    graphs are not included.

    max_states is a hard bound on generic partial states (or on specialized
    Moore-tree completions after structural pruning). Exceeding it raises
    EnumerationLimitExceeded instead of returning an incomplete result.
    max_canonical_search_nodes is the per-canonical-labeling budget;
    exhaustion raises CanonicalSearchLimit.
    """
    if not isinstance(n, int) or isinstance(n, bool) or n < 2:
        raise ValueError("n must be an integer at least 2")
    if (
        not isinstance(min_girth, int)
        or isinstance(min_girth, bool)
        or min_girth < 3
    ):
        raise ValueError("min_girth must be an integer at least 3")
    if max_states is not None and (
        not isinstance(max_states, int)
        or isinstance(max_states, bool)
        or max_states < 1
    ):
        raise ValueError("max_states must be a positive integer or None")

    if max_canonical_search_nodes is not None and (
        not isinstance(max_canonical_search_nodes, int)
        or isinstance(max_canonical_search_nodes, bool)
        or max_canonical_search_nodes < 1
    ):
        raise ValueError(
            "max_canonical_search_nodes must be a positive integer or None"
        )

    even_girth = min_girth + (min_girth % 2)
    moore_part_size = (1 << (even_girth // 2)) - 1
    if n < moore_part_size:
        return
    if n == 15 and even_girth == 8:
        yield from _generate_order_30_girth_8(
            max_states=max_states,
            max_canonical_search_nodes=max_canonical_search_nodes,
        )
        return

    states = 0
    left = {("L", 0)}
    right = {("R", 0)}
    start = nx.Graph()
    start.add_edge(next(iter(left)), next(iter(right)))

    def recurse(graph, left, right, next_left, next_right):
        nonlocal states
        states += 1
        if max_states is not None and states > max_states:
            raise EnumerationLimitExceeded(
                f"canonical augmentation exceeded {max_states} partial states"
            )
        if len(left) == n and len(right) == n and all(
            degree == 3 for _, degree in graph.degree()
        ):
            yield graph.copy()
            return
        if len(left) > n or len(right) > n:
            return

        label = canonical_label(
            graph,
            (left, right),
            max_search_nodes=max_canonical_search_nodes,
            allow_part_swap=True,
        )
        input_index = {vertex: i for i, vertex in enumerate(label.input_order)}
        canonical_position = {vertex: i for i, vertex in enumerate(label.order)}
        generators = label.automorphism_generators
        degree = len(label.input_order)

        edge_candidates = _valid_edge_additions(graph, left, right, min_girth)
        encoded_edges = {
            tuple(sorted((input_index[u], input_index[v])))
            for u, v in edge_candidates
        }
        edge_orbits = _edge_orbits(encoded_edges, generators, degree)
        edge_representatives = []
        for orbit in edge_orbits:
            edge = min(
                orbit,
                key=lambda pair: tuple(
                    sorted(
                        (
                            canonical_position[label.input_order[pair[0]]],
                            canonical_position[label.input_order[pair[1]]],
                        )
                    )
                ),
            )
            edge_representatives.append(
                (
                    tuple(
                        sorted(
                            (
                                canonical_position[label.input_order[edge[0]]],
                                canonical_position[label.input_order[edge[1]]],
                            )
                        )
                    ),
                    label.input_order[edge[0]],
                    label.input_order[edge[1]],
                )
            )
        edge_representatives.sort()

        for _, u, v in edge_representatives:
            child = graph.copy()
            child.add_edge(u, v)
            child_label = canonical_label(
                child,
                (left, right),
                max_search_nodes=max_canonical_search_nodes,
                allow_part_swap=True,
            )
            selected = _canonical_deletion_orbit(child, child_label)
            if frozenset((u, v)) not in selected:
                continue
            yield from recurse(child, left, right, next_left, next_right)

        attachment_candidates = []
        if len(right) < n:
            attachment_candidates.extend(
                input_index[vertex]
                for vertex in left
                if graph.degree(vertex) < 3
            )
        if len(left) < n:
            attachment_candidates.extend(
                input_index[vertex]
                for vertex in right
                if graph.degree(vertex) < 3
            )
        attachment_orbits = _vertex_orbits(
            attachment_candidates, generators, degree
        )
        attachment_representatives = []
        for orbit in attachment_orbits:
            vertex_index = min(
                orbit,
                key=lambda index: canonical_position[label.input_order[index]],
            )
            vertex = label.input_order[vertex_index]
            attach_left = vertex in right
            attachment_representatives.append(
                (canonical_position[vertex], vertex, attach_left)
            )
        attachment_representatives.sort()

        for _, vertex, attach_left in attachment_representatives:
            child = graph.copy()
            if attach_left:
                new_vertex = ("L", next_left)
                child_left = left | {new_vertex}
                child_right = right
                child.add_edge(vertex, new_vertex)
                child_next_left, child_next_right = next_left + 1, next_right
            else:
                new_vertex = ("R", next_right)
                child_left = left
                child_right = right | {new_vertex}
                child.add_edge(vertex, new_vertex)
                child_next_left, child_next_right = next_left, next_right + 1
            child_label = canonical_label(
                child,
                (child_left, child_right),
                max_search_nodes=max_canonical_search_nodes,
                allow_part_swap=True,
            )
            selected = _canonical_deletion_orbit(child, child_label)
            if frozenset((vertex, new_vertex)) not in selected:
                continue
            yield from recurse(
                child,
                child_left,
                child_right,
                child_next_left,
                child_next_right,
            )

    yield from recurse(start, left, right, 1, 1)
