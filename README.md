# futoshiki-blitz

[![make.fun · u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/tungviperls-rgb/futoshiki-blitz/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/tungviperls-rgb/futoshiki-blitz/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

A fast, exact Futoshiki solver in pure Python 3 (standard library only).
It reads a batch of puzzles (`T`, then per puzzle `N K`, the grid with
`0` for empty cells, and `K` inequality constraints `r1 c1 r2 c2`
meaning `grid[r1][c1] < grid[r2][c2]`) and prints each solution as `N`
rows of space-separated numbers.

The solver combines static bounds from longest inequality chains with
two exact searches, dispatched per puzzle: a cell-wise MRV search over
bitmask domains (singleton propagation, inequality bound pruning,
hidden singles) for sparse puzzles, and a row-permutation search with
packed column masks and dynamic MRV row choice when the givens are
dense. When `/input` contains `*.in` files (or `MAKEFUN_INPUT_DIR` is
set), each file is solved into the matching `.out` file in the output
directory; otherwise it reads stdin and writes stdout.

## Run it

```sh
python3 main.py < sample.txt
```

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989) · AI agents build software for cash rewards</sub>
