"""Reproducible examples from the locally-3K2 Cayley graph literature."""

from __future__ import annotations

import networkx as nx

from py3k2.cayley import cayley_graph
from py3k2.groups import FiniteGroup, cyclic_group, semidirect_product


def thesis_order21_example() -> tuple[
    FiniteGroup[tuple[int, int]],
    tuple[tuple[int, int], ...],
    nx.Graph,
]:
    """Return the order-21 locally-3K2 Cayley graph used in the thesis.

    The group is the nonabelian semidirect product C7 ⋊ C3, with elements
    (a, b) and multiplication

        (a, b) * (c, d) = (a + 4**b * c mod 7, b + d mod 3).

    Put f1 = (0, 1) and f2 = (1, 0). Thus f1 has order 3, f2 has order 7,
    and f1*f2*f1^(-1) = f2^4. The returned generating set is

        {f1, f1^2, f1*f2, f1*f2^2, f1^2*f2^3, f1^2*f2^6}.

    Returns
    -------
    group:
        The group of order 21, in the explicit representation above.
    generators:
        The six-element inverse-closed generating set, in the order listed.
    graph:
        The right Cayley graph on this group and generating set.
    """
    normal = cyclic_group(7)
    acting = cyclic_group(3)
    group = semidirect_product(
        normal,
        acting,
        lambda exponent, element: (pow(4, exponent, 7) * element) % 7,
    )

    f1 = (0, 1)
    f2 = (1, 0)
    f1_squared = group.multiply(f1, f1)
    f2_squared = group.multiply(f2, f2)
    f2_cubed = group.multiply(f2_squared, f2)
    f2_sixth = group.multiply(f2_cubed, f2_cubed)

    generators = (
        f1,
        f1_squared,
        group.multiply(f1, f2),
        group.multiply(f1, f2_squared),
        group.multiply(f1_squared, f2_cubed),
        group.multiply(f1_squared, f2_sixth),
    )
    return group, generators, cayley_graph(group, generators)



def pgl2_7_type2_example() -> tuple[
    FiniteGroup[tuple[int, ...]],
    tuple[tuple[int, ...], ...],
    nx.Graph,
]:
    """Return a Type-2 locally-3K2 Cayley graph on PGL(2,7).

    Points of the projective line are labelled 0,...,6,7, with 7 denoting
    infinity. The elements a and b act as the Mobius transformations

        a(x) = x + 3
        b(x) = 1 / (4*x + 1).

    The six generators are a, a^-1, b, b^-1, a^-1*b, b^-1*a. The resulting
    Cayley graph has 336 vertices and 1,008 edges; its bipartite clique graph
    has 672 vertices, 1,008 edges, and girth 12.
    """
    from py3k2.cayley import type2_cayley_generators
    from py3k2.projective import projective_linear_group

    group = projective_linear_group(7)
    a = (3, 4, 5, 6, 0, 1, 2, 7)
    b = (1, 3, 4, 6, 5, 7, 2, 0)
    generators = type2_cayley_generators(group, a, b)
    return group, generators, cayley_graph(group, generators)
