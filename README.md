# Chain Bounds, Bitmask Blitz

[![make.fun bounty](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/qingwaUU/chain-bounds-bitmask-blitz-1451-dec17/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/qingwaUU/chain-bounds-bitmask-blitz-1451-dec17/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

A speed-first Futoshiki solver in pure Python 3 (standard library only,
no network). It reads the single `.in` file in `/input` and writes the
matching `.out` file in `/output`. For local testing, when `/input`
contains no `.in` file it falls back to stdin/stdout.

## How it works

Plain backtracking — and even backtracking that only checks inequalities
between filled cells — times out on hard grids, because an inequality
between two empty cells still constrains both. This solver propagates
those constraints before it ever guesses:

- **Bitmask domains.** Each cell's candidates are a single integer
  bitmask (bit `v-1` set means value `v` is still possible), so domain
  intersection, singleton tests, and candidate counts are single
  machine-word operations (`&`, `bit_count()`).
- **Inequality chain bounds.** The `<` constraints form a DAG. A Kahn
  topological pass computes, for every cell, `lo = 1 + longest chain of
  predecessors` and `hi = N - longest chain of successors`, and the
  initial domain is intersected with `[lo, hi]`. Bounds flow *through*
  empty cells: a chain of five `<` signs pins its ends even with no
  givens anywhere near.
- **Arc consistency.** Whenever a cell's domain shrinks, every incident
  inequality is re-checked: `a < b` forces `b > min(a)` and
  `a < max(b)`, applied as bitmask intersections and queued until a
  fixpoint. For a strict-less-than constraint, min/max pruning is full
  arc consistency.
- **Singleton cascade.** An assigned value is eliminated from all row
  and column peers, which can create new singletons and new arc
  tightenings, all driven by one work queue.
- **Hidden singles.** Each row/column is scanned with a once/twice bit
  trick (`twice |= once & d; once |= d`): values appearing in exactly
  one cell of a unit are assigned there, and a value with no home in a
  unit is an immediate contradiction.
- **Naked pairs.** As a second tier, only once hidden singles reach a
  fixpoint: two cells in a unit sharing the same two-candidate domain
  lock those values out of the rest of the unit. Running it only at a
  fixpoint keeps easy puzzles from paying for it repeatedly.
- **Two-mode search.** Only when propagation stalls does it branch,
  copying the flat domain list (at most 64 ints) per branch — cheaper
  than an undo trail at this size. It starts with plain MRV (fewest
  candidates, ties by inequality degree), which is cheapest per node
  and settles most puzzles in a handful of nodes. If a puzzle blows a
  250-node budget it restarts with a stronger heuristic — minimum
  candidates over weighted dynamic degree, where an unsolved
  inequality neighbour weighs 30× an unsolved row/column peer —
  which measured ~3× fewer nodes on minimal unique 8×8 grids. Values
  are tried small-first for cells that must be smaller than many
  others, large-first for cells that must be larger.

Parsing is a single `map(int, data.split())` over the raw bytes, peers
and units are cached per grid size `N`, and the hot propagation loop
keeps everything in local variables.

## Input / output

Input: `T` puzzles; each is `N K`, then `N` rows of `N` integers
(`0` = empty), then `K` lines `r1 c1 r2 c2` (0-indexed) meaning
`grid[r1][c1] < grid[r2][c2]`. Rows and columns of the solution are
permutations of `1..N`. Output: per puzzle, `N` lines of
space-separated integers, no blank lines between puzzles.

## License

MIT — see [LICENSE](LICENSE).
