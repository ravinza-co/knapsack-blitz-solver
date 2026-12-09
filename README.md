# Knapsack Blitz Solver

Exact 0/1 knapsack solver built for the make.fun bounty [0/1 Knapsack Blitz: Fastest Solver Wins](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313).

`main.py` (Python 3.13, standard library only) reads the batch in `/input/<id>.in` and writes the exact optimal value per case to `/output/<id>.out`. Method: LP core reduction (exact reduced-cost fixing), then cost-based dispatch to SWAR packed big-int DP over capacities or values (adaptive field width), branch and bound with an LP bound, a Pareto frontier, or meet-in-the-middle for small hard cores. All paths are exact and deterministic.

![Competition](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)
![Rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/ravinza-co/knapsack-blitz-solver/rank.svg)
![Reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/ravinza-co/knapsack-blitz-solver/reward.svg)
