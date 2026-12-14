[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![make.fun · rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/inifikry/min-vertex-cover-makefun/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![make.fun · reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/inifikry/min-vertex-cover-makefun/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
# Minimum Vertex Cover: Fast Exact Graph Kernel

Exact minimum vertex cover sizes for a batch of graphs with up to 40
vertices each, in pure Python 3.13 (standard library only).

## Approach

Adjacency is stored as integer bitmasks, so duplicate edge lines are
absorbed for free and neighbourhood operations are single machine-word
style bit operations. Each graph is split into connected components;
isolated vertices never enter a cover.

- A bipartite component is solved exactly by Koenig's theorem: the
  minimum cover equals a maximum matching, found with Kuhn's
  augmenting-path algorithm. This covers trees, forests, grids,
  even cycles, crowns and complete bipartite graphs in polynomial time.
- Any other component is solved through its maximum independent set
  (alpha), with cover = component size - alpha. The strategy depends
  on the component's average degree:
  - Sparse (average degree below 6): branch and bound with leaf
    reductions and degree-2 folding (a degree-2 vertex whose
    neighbours are non-adjacent is folded into one merged vertex,
    raising alpha by exactly one), branching on a maximum-degree
    vertex, pruned by a greedy clique-cover bound.
  - Denser: alpha is a maximum clique of the complement graph,
    solved with a bitmask branch and bound in the style of Tomita's
    MCQ / BBMC, where greedy colouring of the candidates gives the
    pruning bound. Degree-at-most-1 vertices are taken first.
- Both searches start from a greedy minimum-degree independent set as
  the incumbent lower bound.

All choices are deterministic, so repeated runs write identical bytes.

## Complexity

Bipartite components are polynomial. The general problem is NP-hard;
the branch-and-bound searches are exponential in the worst case but,
with the reductions and bounds above, solve 40-vertex components of
every density in milliseconds. Memory use is O(N) bitmasks per graph
plus recursion depth at most N.

## Running

The program reads the single input file in `$MAKEFUN_INPUT_DIR`
(falling back to `/input`) and writes answers, one integer per graph,
to the same-named `.out` file in `$MAKEFUN_OUTPUT_DIR` (falling back
to `/output`):

    python3 -P -s main.py
