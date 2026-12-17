# Relevant-Change, Dirty-Unit Blitz

[![make.fun bounty](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/qingwaUU/chain-bounds-bitmask-blitz-1451-dec17/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/qingwaUU/chain-bounds-bitmask-blitz-1451-dec17/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

A speed-first Futoshiki solver in pure Python 3 (standard library only,
no network). It reads the single `.in` file in `/input` (or
`MAKEFUN_INPUT_DIR`) and writes the matching `.out` file in `/output`
(or `MAKEFUN_OUTPUT_DIR`). For local testing, when the input directory
contains no `.in` file it falls back to stdin/stdout.

## How it works

Plain backtracking — and even backtracking that only checks inequalities
between filled cells — times out on hard grids, because an inequality
between two empty cells still constrains both. This solver propagates
those constraints before it ever guesses:

- **Bitmask domains.** Each cell's candidates are a single integer
  bitmask (bit `v-1` set means value `v` is still possible), so domain
  intersection, singleton tests, and candidate counts are single
  machine-word operations, with lookup tables for the greater/smaller
  arc masks and min/max/popcount over 8-bit domains.
- **Inequality chain bounds.** The `<` constraints form a DAG. A Kahn
  topological pass computes, for every cell, `lo = 1 + longest chain of
  predecessors` and `hi = N - longest chain of successors`, and the
  initial domain is intersected with `[lo, hi]`. Bounds flow *through*
  empty cells: a chain of five `<` signs pins its ends even with no
  givens anywhere near.
- **Arc consistency.** Whenever a cell's domain shrinks in a way that
  matters, every incident inequality is re-checked: `a < b` forces
  `b > min(a)` and `a < max(b)`, applied as bitmask intersections.
  For a strict-less-than constraint, min/max pruning is full arc
  consistency.
- **Relevant-change queue (iteration 2).** A shrunken cell is only
  re-queued when it became a singleton or its min/max moved — the
  only changes peer elimination and arc pruning can react to. Other
  shrinks are picked up directly by the hidden-single scan, so the
  queue never rechecks a cell whose neighbours cannot learn anything.
- **Dirty-unit hidden singles (iteration 2).** Each row/column is
  scanned with a once/twice bit trick (`twice |= once & d; once |= d`):
  values appearing in exactly one cell of a unit are assigned there,
  and a value with no home in a unit is an immediate contradiction.
  Only units containing a changed cell are scanned, tracked as a
  2N-bit dirty mask, instead of all 2N units on every round.
- **Naked pairs, budgeted.** Two cells in a unit sharing the same
  two-candidate domain lock those values out of the rest of the unit.
  They run at the initial fixpoint; search nodes skip them (more
  nodes, less time), and a 400-node budget restart re-enables them
  at every node if a puzzle turns hard.
- **MRV search.** Only when propagation stalls does it branch,
  copying the flat domain list (at most 64 ints) per branch. It picks
  fewest candidates, ties by inequality degree, and tries values
  small-first for cells that must be smaller than many others,
  large-first for the opposite.

Parsing is a single `map(int, data.split())` over the raw bytes, peers
and units are cached per grid size `N`, the initial queue holds only
the givens, and output is built with `map(int.bit_length, ...)` plus
a digit table. Measured locally against iteration 1: ~25% less CPU
on the public dev cases, ~3x less on generated sparse puzzles, with
identical outputs.

## Input / output

Input: `T` puzzles; each is `N K`, then `N` rows of `N` integers
(`0` = empty), then `K` lines `r1 c1 r2 c2` (0-indexed) meaning
`grid[r1][c1] < grid[r2][c2]`. Rows and columns of the solution are
permutations of `1..N`. Output: per puzzle, `N` lines of
space-separated integers, no blank lines between puzzles.

## License

MIT — see [LICENSE](LICENSE).
