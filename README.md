# Knapsack Blitz — exact 0/1 knapsack solver

[![make.fun bounty](https://img.shields.io/badge/make.fun-bounty-blue)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

Entry for the make.fun bounty [0/1 Knapsack Blitz: Fastest Solver Wins](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313).

`main.py` (Python 3.13, stdlib only) reads a batch of cases from
`/input/<id>.in` and writes one answer per line to `/output/<id>.out`.

## Method — per-case dispatch

- **All items fit** → sum of values.
- **Meet in the middle** (n ≤ 30) → Pareto-pruned subset halves + two-pointer
  combine; each half's frontier is pruned after every item, so the working
  lists stay near frontier size (~10²) instead of 2^(n/2).
- **SWAR capacity DP** (n·W small) → one big int holds one lane per capacity;
  lane c is the best value with weight ≤ c. Per item: add the value to every
  lane at once, shift up by the weight, take the elementwise max — 13 big-int
  ops, with the max done via a guard-biased subtraction (no cross-lane
  borrow) in 9 ops.
- **SWAR value DP** (n·total-value small) → one lane per value; lane j is the
  min weight to reach value ≥ j, same packed arithmetic with elementwise min.
- **Same-weight grouping** → for one weight only the ⌊W/w⌋ best values can
  ever be taken together; the rest are dropped before solving (e.g. N=20,000,
  W=60 collapses to ~282 items).
- Tiny cases (n·W ≤ 2000) use a plain list DP.

Lane widths are tuned per case from the max achievable value/weight, so the
packed integers are never wider than they need to be.

## Local verification

A harness replicating all 10 hidden-test shapes from the bounty rules (plus
the 4 public examples) passes 14/14, and ~1,200 randomized stress cases agree
with an independent Pareto-frontier reference. Solve-only times on this
machine: practice test (20 cases, N=80–120, W=500–800) ~16 ms; MITM cases
(N=26/28/30) ~0.3 ms each; N=20,000/W=60 ~8 ms; N=500 value-DP ~13 ms each.
