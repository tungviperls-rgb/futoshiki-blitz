[![make.fun · u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/tungviperls-rgb/futoshiki-blitz/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/tungviperls-rgb/futoshiki-blitz/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

# Futoshiki Blitz — fastest inequality grid solver (v2)

Exact Futoshiki solver in pure Python (standard library only). It reads a
batch of puzzles from `/input/<id>.in` (or `MAKEFUN_INPUT_DIR`) and writes
the solved grids to `/output/<id>.out` (or `MAKEFUN_OUTPUT_DIR`); run by
hand without an input directory it reads stdin and writes stdout.

The solver keeps a bitmask domain per cell and searches depth-first with
a trail (no domain copying): queue-driven propagation combines singleton
elimination over row/column peers, inequality bound pruning seeded by
static longest-chain bounds, and hidden singles scanned only in dirtied
units. Branching is minimum-remaining-values with inequality-degree
tie-breaking, trying larger values first.

Competition: https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989
