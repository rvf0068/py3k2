from __future__ import annotations

from collections import defaultdict, deque
from collections.abc import Hashable, Iterable
from dataclasses import dataclass

import networkx as nx


class CanonicalSearchLimit(RuntimeError):
    """Raised when exact canonical labeling exceeds its explicit node budget."""


@dataclass(frozen=True)
class CanonicalLabel:
    """Canonical bipartite certificate and automorphism generators.

    ``code`` is selected from leaves of the deterministic ordered
    refinement/individualization search. It is an exact side-preserving
    isomorphism invariant, but not necessarily the absolute minimum adjacency
    code over all side-preserving vertex permutations.

    input_order records the node order used to index permutations.
    order[i] is the original graph vertex placed at canonical position i.
    Each automorphism generator maps input indices to input indices.
    """

    code: tuple[int, ...]
    input_order: tuple[Hashable, ...]
    order: tuple[Hashable, ...]
    automorphism_generators: tuple[tuple[int, ...], ...]
    search_nodes: int


def _checked_parts(graph, parts):
    if graph.is_directed() or graph.is_multigraph() or nx.number_of_selfloops(graph):
        raise TypeError("canonical labeling requires a simple undirected graph")
    nodes = tuple(graph)
    index = {vertex: i for i, vertex in enumerate(nodes)}
    left, right = map(set, parts)
    if left & right or left | right != set(nodes):
        raise ValueError("parts must partition the graph vertices")
    if any((u in left) == (v in left) for u, v in graph.edges):
        raise ValueError("parts must be a bipartition of the graph")
    return nodes, index, tuple(index[v] for v in left), tuple(index[v] for v in right)


def _orbit(seed, generators, degree):
    seen = {seed}
    queue = deque([seed])
    inverses = []
    for permutation in generators:
        inverse = [0] * degree
        for i, image in enumerate(permutation):
            inverse[image] = i
        inverses.append(tuple(inverse))
    steps = (*generators, *inverses)
    while queue:
        vertex = queue.popleft()
        for permutation in steps:
            image = permutation[vertex]
            if image not in seen:
                seen.add(image)
                queue.append(image)
    return seen


def _canonical_label_side_preserving(
    graph: nx.Graph,
    parts: tuple[Iterable[Hashable], Iterable[Hashable]],
    *,
    max_search_nodes: int | None = None,
) -> CanonicalLabel:
    """Compute an exact canonical labeling under bipartition-preserving isomorphism.

    The implementation uses equitable color refinement followed by exact
    individualization/refinement search. It also returns generators for the
    full side-preserving automorphism group, discovered from equal canonical
    forms of individualized branches.

    This is intentionally dependency-free (apart from NetworkX). The optional
    node budget is a safety valve: on exhaustion it raises
    CanonicalSearchLimit rather than returning an approximate form. It is
    aimed at modest graphs and is not a substitute for nauty/bliss on very
    large or highly symmetric instances.
    """
    if max_search_nodes is not None and (
        not isinstance(max_search_nodes, int)
        or isinstance(max_search_nodes, bool)
        or max_search_nodes < 1
    ):
        raise ValueError("max_search_nodes must be a positive integer or None")
    nodes, index, left, right = _checked_parts(graph, parts)
    n = len(nodes)
    adjacency = [0] * n
    for u, v in graph.edges:
        i, j = index[u], index[v]
        adjacency[i] |= 1 << j
        adjacency[j] |= 1 << i

    initial = tuple(cell for cell in (left, right) if cell)
    search_nodes = 0

    def refine(partition):
        partition = tuple(tuple(cell) for cell in partition if cell)
        while True:
            masks = []
            for cell in partition:
                mask = 0
                for vertex in cell:
                    mask |= 1 << vertex
                masks.append(mask)
            changed = False
            refined = []
            for cell in partition:
                buckets = defaultdict(list)
                for vertex in cell:
                    signature = tuple(
                        (adjacency[vertex] & mask).bit_count() for mask in masks
                    )
                    buckets[signature].append(vertex)
                if len(buckets) > 1:
                    changed = True
                for signature in sorted(buckets):
                    refined.append(tuple(buckets[signature]))
            partition = tuple(refined)
            if not changed:
                return partition

    def visit(partition, fixed):
        nonlocal search_nodes
        search_nodes += 1
        if max_search_nodes is not None and search_nodes > max_search_nodes:
            raise CanonicalSearchLimit(
                f"canonical labeling exceeded {max_search_nodes} search nodes"
            )
        partition = refine(partition)
        branch_cell = None
        branch_index = -1
        for i, cell in enumerate(partition):
            if len(cell) > 1 and (branch_cell is None or len(cell) < len(branch_cell)):
                branch_cell, branch_index = cell, i
        if branch_cell is None:
            order = tuple(cell[0] for cell in partition)
            order_index = {vertex: position for position, vertex in enumerate(order)}
            fixed_positions = tuple(order_index[vertex] for vertex in fixed)
            adjacency_code = tuple(
                1 if adjacency[order[i]] & (1 << order[j]) else 0
                for i in range(n)
                for j in range(i + 1, n)
            )
            # The fixed-position prefix is an internal search key. It ensures
            # that equal individualized forms define automorphisms fixing all
            # previously individualized vertices. The public form contains
            # only the canonical adjacency matrix.
            return (fixed_positions, adjacency_code), order, []

        best_code = None
        best_order = None
        generators = []
        branch_representatives = []  # (code, canonical order)
        covered = set()

        # Vertices in one bipartition class with identical neighborhoods are
        # true twins. Their transpositions are explicit automorphisms, so
        # exploit them before the recursive search (crucial for large sets of
        # isolated vertices and other highly symmetric partial graphs).
        twin_buckets = defaultdict(list)
        for vertex in branch_cell:
            twin_buckets[adjacency[vertex]].append(vertex)
        for twins in twin_buckets.values():
            if len(twins) > 1:
                pivot = twins[0]
                for other in twins[1:]:
                    permutation = list(range(n))
                    permutation[pivot], permutation[other] = other, pivot
                    generators.append(tuple(permutation))

        for vertex in branch_cell:
            if vertex in covered:
                continue
            rest = tuple(v for v in branch_cell if v != vertex)
            child_partition = (
                partition[:branch_index]
                + ((vertex,), rest)
                + partition[branch_index + 1 :]
            )
            child_code, child_order, child_generators = visit(
                child_partition, fixed + (vertex,)
            )
            generators.extend(child_generators)
            for previous_code, previous_order in branch_representatives:
                if child_code == previous_code:
                    # Mapping child_order positionwise to previous_order is an
                    # automorphism fixing the earlier individualized vertices.
                    permutation = [0] * n
                    for source, target in zip(child_order, previous_order, strict=True):
                        permutation[source] = target
                    generators.append(tuple(permutation))
                    break
            else:
                branch_representatives.append((child_code, child_order))

            if best_code is None or child_code[1] < best_code[1]:
                best_code, best_order = child_code, child_order
            if generators:
                covered.update(_orbit(vertex, generators, n))

        # Keep a compact generating set; duplicate permutations are common
        # because stabilizer generators are returned up several recursion levels.
        unique = tuple(dict.fromkeys(generators))
        return best_code, best_order, list(unique)

    _, order, generators = visit(initial, ())
    canonical_code = (len(left),) + tuple(
        1 if adjacency[order[i]] & (1 << order[j]) else 0
        for i in range(n)
        for j in range(i + 1, n)
    )
    return CanonicalLabel(
        code=canonical_code,
        input_order=nodes,
        order=tuple(nodes[i] for i in order),
        automorphism_generators=tuple(generators),
        search_nodes=search_nodes,
    )


def canonical_label(
    graph: nx.Graph,
    parts: tuple[Iterable[Hashable], Iterable[Hashable]],
    *,
    max_search_nodes: int | None = None,
    allow_part_swap: bool = False,
) -> CanonicalLabel:
    """Compute an exact canonical labeling of a bipartite graph.

    The side-preserving code is the least adjacency certificate among
    leaves reached by the deterministic ordered refinement/individualization
    search. It is an exact isomorphism invariant, but not necessarily the
    absolute minimum adjacency code over all side-preserving vertex
    permutations: refinement canonically orders its cells, and the search
    does not permute those cells.

    By default, isomorphisms must preserve the supplied parts. If
    allow_part_swap is true, the graph must be connected (or empty), and
    isomorphisms may also exchange the two parts. In that mode the returned
    generators span the full uncolored automorphism group. The node budget is
    shared by the two orientation searches.
    """
    left, right = tuple(parts[0]), tuple(parts[1])
    first = _canonical_label_side_preserving(
        graph, (left, right), max_search_nodes=max_search_nodes
    )
    if not allow_part_swap:
        return first
    if graph.number_of_nodes() and not nx.is_connected(graph):
        raise ValueError(
            "allow_part_swap=True requires a connected graph; "
            "component-wise part flips need separate treatment"
        )

    remaining = None
    if max_search_nodes is not None:
        remaining = max_search_nodes - first.search_nodes
        if remaining < 1:
            raise CanonicalSearchLimit(
                f"canonical labeling exceeded {max_search_nodes} search nodes"
            )
    second = _canonical_label_side_preserving(
        graph, (right, left), max_search_nodes=remaining
    )
    chosen = first if first.code <= second.code else second
    generators = list(first.automorphism_generators)
    generators.extend(second.automorphism_generators)
    if first.code == second.code:
        index = {vertex: i for i, vertex in enumerate(first.input_order)}
        permutation = [0] * len(first.input_order)
        for source, target in zip(first.order, second.order, strict=True):
            permutation[index[source]] = index[target]
        generators.append(tuple(permutation))
    return CanonicalLabel(
        code=chosen.code,
        input_order=first.input_order,
        order=chosen.order,
        automorphism_generators=tuple(dict.fromkeys(generators)),
        search_nodes=first.search_nodes + second.search_nodes,
    )
