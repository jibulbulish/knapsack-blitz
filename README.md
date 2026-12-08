# 0/1 Knapsack Blitz — exact solver

[![make.fun competition](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/jibulbulish/knapsack-blitz/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/jibulbulish/knapsack-blitz/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

Exact 0/1 knapsack solver in Python 3.13 (standard library only), built for the
[make.fun competition "0/1 Knapsack Blitz: Fastest Solver Wins"](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313).
It reads a batch of cases from `/input/<id>.in` and writes one exact optimal
value per case to `/output/<id>.out`.

## How it works

Per case, the solver picks the cheapest exact method for the bound that case
meets:

- **All-fit shortcut** — if every usable item fits, the answer is the sum of
  their values.
- **SWAR packed DP over capacity** — the DP array (one lane per capacity,
  holding the best value) is packed into a single Python integer; each item
  costs one shift, one add and one per-lane max, all as big-int operations.
- **SWAR packed DP over values** — `dp[x]` is the minimum weight for total
  value `x`, packed the same way with a per-lane min.
- **Meet in the middle** for small item counts (n ≤ 34).
- **Pareto-frontier DP** as an exact fallback.

Before solving, each case is reduced without changing its optimum:

- items heavier than `W` and items of value 0 are dropped;
- equal-weight items are grouped (only the `floor(W/w)` best values of a
  weight class can ever be used) and equal-value items likewise;
- **LP pegging** with exact integer arithmetic fixes items that are provably
  in every optimal solution, or in none, using the fractional-knapsack bound
  (reduced-cost fixing). The density order is verified exactly, so the fixing
  can never change the optimum. On the public practice test this shrinks the
  typical core from ~100 items to a handful.

## Running it

```sh
python3 main.py   # reads /input/<id>.in, writes /output/<id>.out
```

Input format: first line `T`, then per case a line `N W` followed by `N`
lines `weight value`. Output: `T` lines, one exact maximum total value each.

## Verification

- All 4 public examples from the kit match their reference outputs.
- 733 randomized cases checked against brute force (small n) and independent
  textbook DPs (larger n), including edge cases (`N = 0`, `W = 0`, all items
  too heavy, exact fits, zero values, equal items, `W = 10^18`) — 0 failures.
- 10 hidden-test-like batches (1,586 cases) checked against independent
  references — 0 failures.

Local timings (solver CPU, excluding ~27 ms Python startup) on batches built
like the hidden tests: edges ~3 ms, 1,500 small cases ~23 ms, all-fit 15,000
items ~41 ms (mostly parsing the 1 MB input), N = 20,000 / W = 4,000 ~17 ms,
mixed 40 cases ~6 ms, meet-in-the-middle ~1 ms, N = 150 / W = 8,000 ~3 ms,
N = 20,000 / W = 60 ~23 ms, practice-like 20 cases ~6 ms, small values ~7 ms.
Total ≈ 130 ms for all ten batches — a wide margin under the 1–1.6 s caps
even at the grader's stated 4–5x slowdown.

## License

MIT — see [LICENSE](LICENSE).
