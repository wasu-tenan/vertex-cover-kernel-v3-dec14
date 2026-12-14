# Minimum Vertex Cover — Fast Exact Graph Kernel

[![make.fun competition](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/wasu-tenan/vertex-cover-kernel-v3-dec14/rank.svg)](https://make.fun/)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/wasu-tenan/vertex-cover-kernel-v3-dec14/reward.svg)](https://make.fun/)

Exact minimum vertex cover sizes for batches of up to 64 graphs of up to
40 vertices, in pure Python (standard library only). Least CPU wins on
[make.fun](https://make.fun/).

## Method

Minimum vertex cover = n − maximum independent set. The solver computes
the maximum independent set with a bitmask branch-and-bound in the style
of Tomita's MCS maximum-clique search, run in complement form:

- Candidate sets are Python `int` bitmasks; adjacency is one mask per vertex.
- The upper bound is a greedy clique cover of the candidates (colouring
  the complement graph) with a colour cutoff: colouring stops one class
  past the incumbent limit, and only that critical class plus the
  uncoloured remainder are branched on — no colour order list is built.
- The initial lower bound is a greedy independent set improved by
  (1,2)-swaps.
- Isolated vertices and leaves are reduced away first; vertices are
  relabelled by increasing degree when cheap; disconnected graphs are
  split into components; bipartite graphs are solved directly by
  Koenig's theorem via maximum matching.

## Interface

Reads the batch from `/input/<id>.in` (or `$MAKEFUN_INPUT_DIR`) and
writes one exact minimum vertex cover size per line to
`/output/<id>.out` (or `$MAKEFUN_OUTPUT_DIR`).
