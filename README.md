# Chromatic Blitz — Bit-Sliced SWAR Graph Coloring Solver

[![make.fun Competition](https://make.fun/badge/u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639.svg)](https://make.fun/c/u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639)
[![Entry Rank](https://make.fun/badge/u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639/Past-Tang/algo-chromatic-blitz/rank.svg)](https://make.fun/c/u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639)
[![Entry Reward](https://make.fun/badge/u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639/Past-Tang/algo-chromatic-blitz/reward.svg)](https://make.fun/c/u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639)

Pure Python 3.13 standard-library exact chromatic number solver for [Chromatic Blitz: Fastest Graph Coloring Solver](https://make.fun/bounty/u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639) on [make.fun](https://make.fun).

## Algorithm Overview

Computes the exact chromatic number $\chi(G)$ for batches of up to 64 undirected graphs ($1 \le N \le 32$, $0 \le M \le 1{,}000$, allowing isolated vertices, disconnected components, and repeated/reversed edges) using only Python 3.13 built-ins and C stdlib primitives:

1. **Incremental 1024-Bit C-Speed Batch Parsing**: Lazily expands an edge-line lookup table (`b"u v"` $\to$ symmetric 1024-bit adjacency mask) only up to the maximum observed $N$ (zero wasted setup on small graphs), collapses all $M$ edges (deduplicating when $M > N^2/2$) in a single C fold via `_functools.reduce(_operator.or_, map(...))`, and unpacks 32-bit adjacency masks via `memoryview(mv.to_bytes(n << 2, "little")).cast("I").tolist()`.
2. **Global Twin Compression & Early-Exit Bipartite BFS**: Deduplicates false twins ($N(u) = N(v)$) globally in one hash pass before splitting connected components with an early-exit bitmask BFS (`while f and (rem or not bip)`), solving edgeless ($\chi = 1$) and bipartite ($\chi = 2$) graphs in $O(N)$ while sharing a global lower bound across components.
3. **Unbounded 2-Direction Suffix Clique Lower Bound & Lazy Iterative $k$-Core Kernelization**: Combines LSB and full-suffix MSB greedy clique passes (`cc > bw`, removing the artificial prefix cutoff) for tighter $\omega(G)$ bounds, and lazily peels vertices with degree $< k$ whenever $N_c \ge 16$, $k \ge 4$, and $\delta(H) < k$ (zero overhead on small/low-chromatic graphs while immediately eliminating branching explosions on heterogeneous-degree and unit-disk graphs).
4. **Zero-Invert Allowed-Mask 5-Bitplane SWAR Exact $k$-Coloring Engine**: Tracks all 32 vertices' saturation degrees across five 32-bit bitplanes (`b0..b4`, guarding `b4`, `b3`, and `b2` for low-chromatic graphs) with carry-save half-adder updates, maintains allowed-color bitmasks (`allow[ci] ^= ic`), applies Zero-Impact Color Dominance (`if not ic`) iteratively in a `while` loop without recursion, tries new colors before existing colors in precomputed forward tuple order (`FWDT`), performs exact critical-vertex lookahead (`ms == k - 1` and `ic & mm`), and exits cleanly via `os._exit(0)` after closing the output file.

## Usage

Reads `/input/<id>.in` and writes `/output/<id>.out` (also respects `MAKEFUN_INPUT_DIR` and `MAKEFUN_OUTPUT_DIR` for local testing):

```bash
python3.13 main.py
```

## License

[MIT](LICENSE)
