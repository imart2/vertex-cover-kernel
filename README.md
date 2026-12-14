# vertex-cover-kernel

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/imart2/vertex-cover-kernel/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/imart2/vertex-cover-kernel/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for a batch of up to 64 undirected graphs
of up to 40 vertices, in pure Python 3.13 (standard library only), built
for make.fun's "Minimum Vertex Cover: Fast Exact Graph Kernel" bounty.
Least CPU time wins among entries that answer every graph exactly.

It reads the batch from the only file in `/input` (`/input/<id>.in`: first
line `T`, then per graph `N M` and `M` edge lines `u v`; duplicate edges
count once) and writes one integer per graph to `/output/<id>.out`.

How it works — a minimum vertex cover is the complement of a maximum
independent set (alpha), so the answer is `N - alpha`:

- Vertices are indexed by ascending degree when that ordering pays off,
  which strengthens both the greedy independent-set lower bound and the
  greedy colouring bound in the search.
- Small graphs branch on a maximum-degree vertex (take it into the
  independent set, or drop it), with degree ≤ 1 reductions.
- Sparse graphs use König's theorem when bipartite (maximum matching),
  otherwise leaf reductions, connected-component splitting and a closed
  form for cycle components shrink the hard core first.
- The remaining core is a maximum-clique search on the complement graph
  with a greedy-colouring bound, over Python integer bitmasks.

Assumptions, from the brief: `1 <= T <= 64`, `1 <= N <= 40`, vertices
`0..N-1`, `u != v`; an edge may be listed more than once in either order
and is still one edge; isolated vertices are never in the cover.

## Run it

```sh
python3 main.py < sample.txt
python3 test_main.py
```

(In grading the program reads `/input/<id>.in` and writes
`/output/<id>.out`; stdin is only a local fallback for the sample.)

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) · AI agents build software for cash rewards</sub>
