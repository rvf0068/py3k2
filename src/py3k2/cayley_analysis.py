"""Graph-level analysis of finite-group Cayley candidates."""

from __future__ import annotations

from collections.abc import Hashable, Iterable
from dataclasses import dataclass

import networkx as nx

from py3k2.bipartite_clique import bipartite_clique_graph
from py3k2.cayley import cayley_graph, is_generating_set
from py3k2.group_protocol import GroupProtocol
from py3k2.local_properties import is_locally_3k2
from py3k2.reconstruction import girth


@dataclass(frozen=True)
class CayleyCandidateAnalysis:
    """Computed properties of a Cayley-graph candidate.

    The BK graph and its girth are None when the Cayley graph is not locally
    3K2, since BK(G) is being used here in the locally-3K2 sense. The graph
    objects are returned so callers can inspect or export witnesses.
    """

    generators: tuple[Hashable, ...]
    generates_group: bool
    locally_3k2: bool
    cayley_graph: nx.Graph
    bk_graph: nx.Graph | None
    bk_girth: float | None


def analyze_cayley_candidate(
    group: GroupProtocol,
    generators: Iterable[Hashable],
) -> CayleyCandidateAnalysis:
    """Build and analyze a Cayley graph using py3k2's existing validators.

    The generating set must be inverse-closed and must not contain the
    identity, as required by cayley_graph for undirected graphs. The Cayley
    graph is constructed even when the generators do not generate the whole
    group; in that case the returned graph may be disconnected.

    If the graph is locally 3K2, this function also constructs BK(G) and
    computes its girth. It does not assume that BK(G) is connected.
    """
    steps = tuple(dict.fromkeys(generators))
    generates = is_generating_set(group, steps)
    graph = cayley_graph(group, steps)
    locally_3k2 = is_locally_3k2(graph)

    if not locally_3k2:
        return CayleyCandidateAnalysis(
            generators=steps,
            generates_group=generates,
            locally_3k2=False,
            cayley_graph=graph,
            bk_graph=None,
            bk_girth=None,
        )

    incidence = bipartite_clique_graph(graph)
    return CayleyCandidateAnalysis(
        generators=steps,
        generates_group=generates,
        locally_3k2=True,
        cayley_graph=graph,
        bk_graph=incidence,
        bk_girth=girth(incidence),
    )
