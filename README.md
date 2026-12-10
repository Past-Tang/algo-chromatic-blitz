# Chromatic Blitz — Bit-Sliced SWAR Graph Coloring Solver

[![make.fun Competition](https://make.fun/badge/u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639.svg)](https://make.fun/c/u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639)
[![Entry Rank](https://make.fun/badge/u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639/Past-Tang/algo-chromatic-blitz/rank.svg)](https://make.fun/c/u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639)
[![Entry Reward](https://make.fun/badge/u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639/Past-Tang/algo-chromatic-blitz/reward.svg)](https://make.fun/c/u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639)

Pure Python 3.13 standard-library exact chromatic number solver for [Chromatic Blitz: Fastest Graph Coloring Solver](https://make.fun/c/u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639) on [make.fun](https://make.fun).

## Algorithm Overview

Computes the exact chromatic number $\chi(G)$ for batches of up to 64 undirected graphs ($1 \le N \le 32$, $0 \le M \le 1{,}000$, allowing isolated vertices, disconnected components, and repeated/reversed edges) using only Python 3.13 built-ins and C stdlib primitives:

1. **1024-Bit C-Speed Batch Parsing**: On large batches, builds a 992-entry edge-line lookup table (`b"u v"` $\to$ symmetric 1024-bit adjacency mask), collapses all $M$ edges (with automatic deduplication when $M > \binom{N}{2}$) in a single C fold via `_functools.reduce(_operator.or_, map(...))`, and unpacks 32-bit adjacency masks via `memoryview(mat.to_bytes(...)).cast('I')`. Small batches use a zero-setup direct iterator parser.
2. **Mantel Fast-Path, Bipartite BFS & Exact Reductions**: Resolves edgeless ($\chi=1$), matching/bipartite ($\chi=2$), and complete ($\chi=N$) graphs in $O(N)$; skips component/bipartite BFS via Mantel's theorem when $\min \deg > \lfloor N/2 \rfloor$; splits disconnected components with a shared global lower bound; peels universal vertices ($\chi(G)=1+\chi(G-v)$), false twins ($N(u)=N(v)$), and low-degree vertices ($\deg(v) < \text{lb}$).
3. **2-Direction Maximalized Suffix Clique Bound**: Finds strong cliques via LSB + MSB suffix greedy passes and extends the winning clique to full maximality in $O(w)$, ensuring every remaining vertex starts with saturation $< w$.
4. **Bottom-Up 5-Bitplane SWAR Exact $k$-Coloring Engine**: Represents all 32 vertices' saturation degrees simultaneously across five 32-bit bitplanes (`b0..b4`). Each move updates all affected neighbors in parallel via a carry-save half-adder with zero vertex loops, selects the max-saturation vertex in $O(1)$ via MSB bitplane filtering (with `b4`/`b3` short-circuits), applies exact 1-step forward-checking lookahead (`inc & mm`) on critical vertices ($\text{sat} = k - 1$), terminates on single-vertex leaves (`if not nu: return 1`), and exits cleanly via `os._exit(0)` after closing the output file.

## Usage

Reads `/input/<id>.in` and writes `/output/<id>.out` (also respects `MAKEFUN_INPUT_DIR` and `MAKEFUN_OUTPUT_DIR` for local testing):

```bash
python3.13 main.py
```

## License

[MIT](LICENSE)
