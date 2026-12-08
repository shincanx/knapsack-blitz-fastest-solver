# 0/1 Knapsack Blitz: Fastest Solver Wins

[![make.fun](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/shincanx/knapsack-blitz-fastest-solver/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/shincanx/knapsack-blitz-fastest-solver/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

An exact 0/1 knapsack solver in a single Python 3.13 file (`main.py`, standard
library only, no network), built for the
[make.fun bounty](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313).
It reads a batch of cases — first line `T`, then per case `N W` followed by
`N` lines of `weight value` — and writes one line per case with the maximum
achievable total value within capacity `W`. Every answer is the exact
optimal integer value; no heuristics, no approximations.

In the grading sandbox the batch is read from `/input/<id>.in` and the
answers are written to `/output/<id>.out` (paths overridable with
`MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR`); with no input directory present
the program falls back to standard input / standard output.

## How it stays fast and exact

Per case the solver picks the cheapest exact method for that case's shape:

- **Packed-field SWAR DP over capacities** — the DP row is one big integer
  with one field per capacity; a whole row updates with a handful of
  big-integer ops instead of a Python loop over capacities.
- **Packed-field SWAR DP over values** — same idea with fields holding the
  minimum weight per exact value, for cases with small total value.
- **Meet in the middle** (`n <= 30`) — subset sums encoded as single
  integers, Pareto-pruned per half, combined with binary search.
- **Branch and bound** (`n <= 30`) — density order with a fractional
  knapsack bound from prefix sums; tried first with a node cap and
  abandoned for meet in the middle when the densities are nearly equal
  (the correlated case where branch and bound explodes).

Plus two exact reductions applied before solving: items heavier than `W`
and zero-value items are dropped, and within one weight group only the
best `floor(W / w)` values can ever be used. Every case the bounty
guarantees — `n * W <= 2,000,000`, `n * total value <= 2,000,000`,
`n <= 30`, or every usable item fits — is answered by the method that is
fast under that bound.

## Verified locally

- All 4 public kit examples pass (`ex1-brief`, `ex2-brief`, `ex3-edges`,
  `p1-practice`).
- 1,500 random instances checked against brute force / an independent
  Pareto-frontier solver: all match.
- 10 generated hidden-style test batches (edge cases, 1,500 small cases,
  15,000-item all-fit, N=20,000 / W=60 and W=4,000, mixed 40-case batch,
  N=26/28/30 meet-in-the-middle including a correlated-values case,
  N=150 / W=8,000, N=500 values 1–4) all pass, each well inside its
  1–1.6 s cap end to end including interpreter start-up.
