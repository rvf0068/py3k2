# py3k2

A Python toolkit for constructing and studying locally $3K_2$ graphs, their bipartite clique graphs, and related cubic bipartite graphs.

The project is designed to run on ordinary Python installations, including Termux on Android. SageMath and GAP are not runtime dependencies.

## Initial goals

- Represent finite groups explicitly and construct Cayley graphs.
- Recognize locally $3K_2$ graphs.
- Construct bipartite clique graphs $BK(G)$.
- Reconstruct locally $3K_2$ graphs from cubic bipartite graphs of girth at least 8.
- Study graph automorphisms and regular group actions.
- Provide reproducible examples and independently checkable certificates.

## Development status

Early development. The initial implementation focuses on transparent graph constructions and exact verification. More advanced finite-group and automorphism routines will be added incrementally.

## Installation

Using [uv](https://docs.astral.sh/uv/):

```console
uv sync
uv run pytest
```

Or with pip:

```console
python -m pip install .
```

## Dependencies

The core graph functionality uses [NetworkX](https://networkx.org/). SymPy will be an optional dependency for selected permutation-group computations. No SageMath or GAP installation is required.

## License

MIT. See [LICENSE](LICENSE).
