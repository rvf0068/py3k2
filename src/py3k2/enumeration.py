"""Generate cubic bipartite graphs using three perfect matchings."""
from __future__ import annotations

from collections.abc import Iterator
from itertools import permutations

import networkx as nx

from py3k2.reconstruction import girth


class EnumerationLimitExceeded(RuntimeError):
    """Raised rather than silently returning an incomplete enumeration."""


def _derangements(n: int) -> Iterator[tuple[int, ...]]:
    for p in permutations(range(n)):
        if all(p[i] != i for i in range(n)):
            yield p


def _graph_from_matchings(n, sigma, tau):
    graph = nx.Graph()
    left = [("x", i) for i in range(n)]
    right = [("y", i) for i in range(n)]
    graph.add_nodes_from(left, bipartite=0)
    graph.add_nodes_from(right, bipartite=1)
    for i in range(n):
        graph.add_edge(left[i], right[i], matching=0)
        graph.add_edge(left[i], right[sigma[i]], matching=1)
        graph.add_edge(left[i], right[tau[i]], matching=2)
    graph.graph["bipartition"] = (tuple(left), tuple(right))
    return graph


def generate_cubic_bipartite_graphs(
    n: int, *, min_girth: int = 8, up_to_isomorphism: bool = False,
    max_candidates: int | None = None,
) -> Iterator[nx.Graph]:
    """Yield simple cubic bipartite graphs with n vertices in each part.

    A perfect matching is fixed to the identity. The other two matchings
    are encoded by permutations sigma and tau. Derangements ensure that
    neither overlaps the fixed matching; pointwise inequality ensures the
    other two are edge-disjoint.

    Every bipartite isomorphism type occurs: choose a perfect matching and
    relabel the right part so that it becomes the identity matching. Different
    choices can yield different labelled outputs for the same isomorphism
    type. Swapping sigma and tau is suppressed.

    Optional isomorphism reduction compares each accepted graph against all
    previously yielded representatives. This is exact but expensive.
    max_candidates bounds examined permutation pairs; reaching the bound
    raises EnumerationLimitExceeded so incomplete results are not mistaken
    for a complete enumeration.

    The search space is on the order of (n!)^2. This initial implementation
    is intended for small searches, not yet for the order-30 cage census.
    """
    if not isinstance(n, int) or isinstance(n, bool) or n < 3:
        raise ValueError("n must be an integer at least 3")
    if not isinstance(min_girth, int) or min_girth < 3:
        raise ValueError("min_girth must be an integer at least 3")
    if max_candidates is not None and max_candidates < 0:
        raise ValueError("max_candidates must be nonnegative")
    reps = []
    examined = 0
    perms = tuple(_derangements(n))
    for sigma in perms:
        for tau in perms:
            if sigma >= tau or any(sigma[i] == tau[i] for i in range(n)):
                continue
            if max_candidates is not None and examined >= max_candidates:
                raise EnumerationLimitExceeded(
                    f"stopped after examining {examined} permutation pairs"
                )
            examined += 1
            graph = _graph_from_matchings(n, sigma, tau)
            if girth(graph) < min_girth:
                continue
            if up_to_isomorphism:
                if any(nx.is_isomorphic(graph, old) for old in reps):
                    continue
                reps.append(graph.copy())
            yield graph