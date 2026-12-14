# Minimum Vertex Cover — Fast Exact Solver

![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)
![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/karmilanerila/mvc-fast-exact-v2/rank.svg)
![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/karmilanerila/mvc-fast-exact-v2/reward.svg)

Exact minimum vertex cover sizes for batches of up to 64 undirected
graphs of up to 40 vertices, in pure Python (standard library only).
Reads the batch file from the input directory and writes one integer
per graph to the output directory.

## Approach

The answer per graph is `N - alpha`, where `alpha` is the independence
number. Each graph is split into connected components, leaves and
isolated vertices are stripped with a degree queue, and each remaining
core is dispatched by shape:

- Sparse cores, or cores rich in degree-2 vertices: bitmask
  branch-and-reduce maximum independent set with degree-2 folding,
  component splitting and memoisation.
- Denser cores: bitmask branch-and-bound maximum clique on the
  complement graph (BBMC style), with a greedy-colouring bound seeded
  by a minimum-degree greedy independent set.

All graph state is integer bitmasks, so the hot loops are a handful of
big-int operations per search node.

## Verification

Checked against brute force on thousands of small random and
structured graphs, against known answers (complete, empty, path,
cycle, complete bipartite, Petersen, Kneser K(8,2), 5-cube, disjoint
odd cycles), and on the public examples of the competition kit.
Deterministic: repeated runs produce byte-identical output.

---

Built for [make.fun](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?ref=h379tqrk)
