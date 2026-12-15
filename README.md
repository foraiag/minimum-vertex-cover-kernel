[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/foraiag/minimum-vertex-cover-kernel/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/foraiag/minimum-vertex-cover-kernel/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

# Minimum Vertex Cover: Fast Exact Graph Kernel

Exact minimum vertex cover sizes for a batch of up to 64 undirected graphs
of up to 40 vertices, in pure Python 3.13 (standard library only).

`main.py` reads the single batch file in `/input` and writes one integer
per graph (the size of a minimum vertex cover, in input order) to
`/output/<id>.out`. Input format: line 1 is `T`; each graph is `N M`
followed by `M` edge lines `u v`. Duplicate or reversed edges count once.

## Algorithm

Per graph, adjacency is stored as Python-int bitmasks and the graph is
split into connected components by a bitset BFS that also 2-colours each
component.

- Bipartite components (including forests) are solved exactly by König's
  theorem: minimum vertex cover = maximum matching, found with a greedy
  matching plus Kuhn augmenting paths.
- Other components use `min cover = |V| - max independent set`, where a
  maximum independent set is a maximum clique of the complement graph.
  That is found by Tomita-style branch and bound with a greedy-colouring
  bound over bitmask colour classes. Vertices are first relabelled by
  ascending degree (when degrees vary and the component is not dense),
  which tightens the colouring bound substantially, and greedy cliques
  seeded from the lowest-degree vertices give the initial lower bound.

The solver is exact on every input; there is no time-based cutoff or
approximation. Isolated vertices are never counted.

## Verification

- Matches all three public examples in the kit (brief, edge cases,
  practice) byte for byte.
- Checked against brute-force subset enumeration on 600 random graphs of
  1–14 vertices across densities 0–1: no mismatches.
- Known-answer structured graphs: K40 → 39, empty graph → 0, C39 → 20,
  C40/P40 → 20, star → 1, K20,20 → 20, Petersen → 6, 10×K4 → 30,
  8×C5 → 24.
