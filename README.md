# py3k2

A pure-Python toolkit for constructing and studying locally \(3K_2\) graphs,
their bipartite clique graphs, and related cubic bipartite graphs.

The project is designed for ordinary Python installations, including Termux
on Android. SageMath and GAP are not runtime dependencies.

## Installation

### Termux

Install Python and Git from the Termux package repository. No virtual
environment is needed for this installation: pip installs py3k2 and its
NetworkX dependency in your user site, under your home directory.

~~~console
pkg update
pkg upgrade
pkg install python git
git clone https://github.com/rvf0068/py3k2.git
cd py3k2
python -m pip install --user .
~~~

Check the installation:

~~~console
python -c "import py3k2, networkx; print('py3k2:', py3k2.__file__); print('NetworkX:', networkx.__version__)"
~~~

To update py3k2 later:

~~~console
cd ~/py3k2
git pull
python -m pip install --user --upgrade .
~~~

Termux manages its own Python and pip packages. Do not run
`pip install --upgrade pip`; update Python and pip with `pkg upgrade`
instead. The `--user` option keeps this project's Python packages in your
user installation rather than writing them into Termux-managed package
directories. If pip reports an externally-managed-environment error on a
future Termux version, do not bypass it blindly; use the installation
method recommended by that Termux version.

### Desktop Linux

With uv:

~~~console
uv sync --extra dev
uv run pytest
~~~

Or with pip:

~~~console
python -m pip install .
~~~

For development, install the test and lint dependencies with:

~~~console
python -m pip install -e ".[dev]"
~~~

## Current functionality

### Finite groups

The module py3k2.groups provides FiniteGroup, which stores a finite group
using an explicit multiplication table. The constructor can build the table
from a Python operation and checks closure, identity, inverses, and
associativity.

Available constructors:

- cyclic_group(n) for the additive cyclic group of order n.
- direct_product(G, H, ...).
- semidirect_product(N, H, action) for a specified action of H on N by
  automorphisms.
- permutation_group(generators) to generate a finite subgroup of a symmetric
  group directly from permutations, with an order cap.
- projective_linear_group(p) for the natural permutation representation of
  PGL(2,p) on the projective line over a prime field.

The permutation-group constructor uses only tuples and Python dictionaries,
so it can generate small examples without SymPy, SageMath, or GAP. It raises
GroupConstructionLimit if the configured maximum group order is exceeded.

The multiplication table uses quadratic memory. Full validation checks
associativity in cubic time, so this representation is intended for
small and medium finite groups, not huge group databases.

### SymPy permutation-group backend

The core package does not depend on SymPy. To use SymPy's Schreier--Sims
algorithms for permutation groups, install the optional extra:

~~~console
python -m pip install "py3k2[sympy]"
~~~

Wrap a SymPy PermutationGroup with SymPyPermutationGroup and pass the adapter
to the same Cayley-graph routines:

~~~python
from sympy.combinatorics import Permutation, PermutationGroup
from py3k2 import SymPyPermutationGroup, cayley_graph, is_generating_set

S3 = PermutationGroup([
    Permutation(0, 1, size=3),
    Permutation(0, 1, 2, size=3),
])
group = SymPyPermutationGroup(S3)
a = Permutation(0, 1, size=3)
b = Permutation(0, 1, 2, size=3)

print(len(group))                         # 6
print(is_generating_set(group, [a, b]))   # True
graph = cayley_graph(group, [a, b, b**-1])
~~~

The adapter obtains group order and tests membership using SymPy, without
building py3k2's quadratic-size multiplication table. Element enumeration is
performed with Schreier--Sims and cached when first requested. A default
max_order=100000 guard protects operations that need all elements; pass
max_order=None to disable it, or choose another positive limit.

This distinction matters for Cayley graphs: constructing the full graph still
requires enumerating every group element and creating the graph's edges.
SymPy therefore removes the multiplication-table bottleneck, but does not
make a huge Cayley graph inexpensive. The adapter is for permutation groups;
matrix groups can be used after supplying a faithful permutation action.

### Cayley graphs

cayley_graph(group, generators) constructs the right Cayley graph with
vertices the elements of the supplied group and edges from g to gs.
For an undirected graph, the generating set must be inverse closed and must
not contain the identity. A generating set is not required to generate the
whole group; the resulting graph can therefore be disconnected.

left_regular_action(group) returns the natural left-regular action, which
acts by automorphisms on this right Cayley graph.

### Locally 3K2 graphs and bipartite clique graphs

is_locally_3k2(G) tests whether every vertex neighborhood induces exactly
three disjoint edges.

For the Type-2 construction from the locally-3K2 Cayley graph literature,
type2_cayley_generators(group, a, b) returns

~~~python
(a, a_inverse, b, b_inverse,
 group.multiply(a_inverse, b), group.multiply(b_inverse, a))
~~~

This constructs a candidate generating set; it does not certify the local
property. Use analyze_cayley_candidate(group, generators) to build the Cayley
graph, test whether it generates the group and is locally 3K2, and, when the
local test passes, construct BK(G) and compute its girth. The returned
CayleyCandidateAnalysis contains the graph objects as well as the computed
flags and girth. Its BK fields are None when the local test fails.

The reproducible pgl2_7_type2_example() returns a Type-2 example on PGL(2,7).
Its Cayley graph has 336 vertices; its bipartite clique graph has 672 vertices
and girth 12.

bipartite_clique_graph(G) constructs the incidence graph between the
vertices of G and its maximal cliques. For locally 3K2 graphs, the maximal
cliques are triangles, and this is the bipartite clique graph BK(G) used in
the thesis.

### Reconstruction

reconstruct_locally_3k2_graph(B) reconstructs a locally 3K2 graph from a
simple cubic bipartite graph of girth at least 8. It can accept an explicit
bipartition. By default it verifies both the local property and the
isomorphism BK(G) ≅ B.

girth(B) computes the shortest cycle length, returning infinity for a
forest. The current implementation is intended for modest graphs; its
straightforward edge-removal/BFS method is not optimized for large censuses.

### Exact bipartite canonical labeling

`canonical_label(B, (X, Y))` computes an exact canonical form under
isomorphisms preserving the supplied bipartition. It returns a CanonicalLabel
with the canonical vertex order, the input node order, and generators for
the full side-preserving automorphism group. Each generator is a permutation
of indices into `input_order`; its image of index i is the index at position
i in that permutation.

The implementation uses equitable color refinement and exact
individualization/refinement search, with a shortcut for true-twin classes.
The returned code is the lexicographically least adjacency certificate among
the leaves reached by this deterministic, ordered refinement search. It is
an exact side-preserving isomorphism invariant, but it is **not necessarily
the absolute minimum adjacency code over all side-preserving vertex
permutations**: the refinement process canonically orders its cells, and the
search does not arbitrarily permute those cells.

The implementation uses only Python and NetworkX. This is a
correctness-oriented foundation for canonical augmentation, not a claim that
the current implementation is competitive with nauty or bliss on every
graph. The search can be exponential; set `max_search_nodes` to impose a
hard budget. Exceeding the budget raises `CanonicalSearchLimit` instead of
returning a partial or approximate canonical form.

Pass `allow_part_swap=True` to identify connected bipartite graphs up to exchange of their two parts. In this mode the returned generators span the full (uncolored) graph automorphism group, including part exchange; the canonical-search node budget is shared by the two orientation searches.

### Enumeration of cubic bipartite graphs

`generate_cubic_bipartite_graphs(n, min_girth=8)` generates simple cubic
bipartite graphs with (n) vertices in each part, retaining those whose
girth is at least the requested bound. It uses a decomposition into three
perfect matchings, fixing one matching to the identity and encoding the
other two by permutations.

Every bipartite isomorphism type is represented after relabelling a chosen
perfect matching to the identity. Different choices of matching can produce
different labelled outputs for the same isomorphism type. Set
`up_to_isomorphism=True` to suppress isomorphic outputs;
this uses pairwise NetworkX isomorphism tests and can be very expensive.
Set `max_candidates` to bound the number of permutation pairs examined.
If that limit is reached, `EnumerationLimitExceeded` is raised rather than
silently presenting a partial result as complete.

The original generator is retained as a transparent reference implementation.
Its search space is on the order of ((n!)^2), so it is not suitable for the
order-30 problem.

The new
`generate_cubic_bipartite_graphs_canonical(n, min_girth=8)` generator uses
canonical construction paths for connected graphs. It starts from K2 and
adds either an admissible edge or a leaf. Candidate extensions are reduced
under the full automorphism group, and each child is accepted only when its
new edge lies in a uniquely selected canonical orbit of deletions that keep
the parent connected. A hard `max_states` limit raises
`EnumerationLimitExceeded` rather than silently returning a partial census.
This generator is intended for connected graphs; at the order-30, girth-8
threshold every graph is necessarily connected.

The first possible order for a cubic bipartite graph of girth at least 8 is
30 vertices (15 in each part), by the bipartite Moore bound. At this equality
case the implementation uses the resulting edge-rooted Moore tree to reduce
the problem to completions of its 16 outer vertices. It checks 5,664
structurally admissible completions; 16 have girth at least 8 and exact
canonical labeling identifies one isomorphism class, the Tutte-Coxeter graph.
This gives a complete order-30 census, not merely a sample. The general
canonical construction-path search is available for other connected
parameter values, but its performance at larger orders still needs
benchmarking.

Example:

~~~python
from py3k2 import generate_cubic_bipartite_graphs

for B in generate_cubic_bipartite_graphs(3, min_girth=4):
    print(B.number_of_nodes(), B.number_of_edges())
~~~

### Automorphisms and regular actions

automorphisms(G) iterates over graph automorphisms using NetworkX.
is_automorphism(G, mapping) checks one proposed automorphism.
is_regular_action(permutations, points, graph=G) verifies that a supplied
set of permutations forms a regular subgroup of the automorphism group
when a graph is supplied.

The regular-action checker verifies the proposed permutations.

`find_regular_automorphism_subgroup(G)` performs an exhaustive search for a
regular subgroup of the automorphism group. It enumerates graph
automorphisms and explores semiregular subgroups, with configurable limits
on the number of automorphisms and subgroups. If a limit is exceeded, it
raises `SearchLimitExceeded`; it does not silently report a negative result.
Finding a regular subgroup certifies that the graph is Cayley. Returning
`None` certifies that it is not Cayley only when the search finishes without
exceeding either limit. For highly symmetric graphs, this computation can
be expensive.

## Example

~~~python
from py3k2 import (
    bipartite_clique_graph,
    cyclic_group,
    cayley_graph,
    is_locally_3k2,
)

C7 = cyclic_group(7)
G = cayley_graph(C7, [1, 6])

print(G.number_of_nodes(), G.number_of_edges())
print(is_locally_3k2(G))  # False: this is a 7-cycle
~~~

A basic locally 3K2 example is the Kneser graph KG(6,2), whose vertices
are the 2-subsets of a 6-element set, with two vertices adjacent when the
corresponding subsets are disjoint. Its bipartite clique graph is cubic and
has girth at least 8; it is used as a reconstruction regression test.


### Reproducible order-21 example

The function `thesis_order21_example()` constructs the nonabelian
\(C_7 \rtimes C_3\), the six-element generating set from the thesis, and
its locally \(3K_2\) Cayley graph. A regression test constructs its
42-vertex bipartite clique graph and exhaustively enumerates its
automorphisms. The automorphism group has order 42 but is not transitive,
so it cannot be a regular group of order 42; hence the bipartite clique
graph is not Cayley.

~~~python
from py3k2 import thesis_order21_example, bipartite_clique_graph, automorphisms

group, generators, G = thesis_order21_example()
B = bipartite_clique_graph(G)
print(len(group), len(generators), G.number_of_nodes(), B.number_of_nodes())
print(len(list(automorphisms(B))))
~~~

## Development and testing

The GitHub Actions workflow runs on Ubuntu for Python 3.10–3.13.

~~~console
uv sync --extra dev
uv run pytest
uv run ruff check .
~~~

## Scope

This is an exploratory research toolkit, not a general-purpose computer
algebra system. The initial priority is transparent constructions and
independently checkable results, with Termux compatibility and minimal
dependencies.

## License

MIT. See LICENSE.


For example, PGL(2,7) has order 336 and acts on the eight points of the
projective line over F7:

~~~python
from py3k2 import projective_linear_group

group = projective_linear_group(7)
print(len(group))  # 336
~~~

The projective-linear constructor uses only pure Python. Its explicit
multiplication table has quadratic memory cost, so its default order limit is
5,000; pass a smaller or larger max_order when appropriate.


Example: analyze the PGL(2,7) Type-2 candidate

~~~python
from py3k2 import analyze_cayley_candidate, pgl2_7_type2_example

group, generators, graph = pgl2_7_type2_example()
result = analyze_cayley_candidate(group, generators)

print(result.generates_group)  # True
print(result.locally_3k2)      # True
print(result.bk_girth)         # 12
~~~
