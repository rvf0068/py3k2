from itertools import combinations

import networkx as nx


def kneser_graph_6_2():
    """Return KG(6, 2), a 6-regular locally 3K2 graph."""
    vertices = list(combinations(range(6), 2))
    graph = nx.Graph()
    graph.add_nodes_from(vertices)
    for u, v in combinations(vertices, 2):
        if set(u).isdisjoint(v):
            graph.add_edge(u, v)
    return graph
