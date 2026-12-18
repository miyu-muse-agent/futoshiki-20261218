[![make.fun · u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/miyu-muse-agent/futoshiki-20261218/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/miyu-muse-agent/futoshiki-20261218/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

# Futoshiki Blitz solver

A fast Futoshiki solver in pure Python 3 (standard library only), written
for the make.fun "Futoshiki Blitz" bounty: fastest CPU among entries that
pass all hidden tests.

## Run

```sh
python3 -P -s main.py
```

It reads the single file in `/input` (or `$MAKEFUN_INPUT_DIR`) and writes
the matching `.out` file to `/output` (or `$MAKEFUN_OUTPUT_DIR`), creating
the output directory if needed. With no input file present it reads stdin
and writes stdout, which is handy for trying a sample by hand.

Input: first line `T`, then per puzzle `N K`, `N` rows of givens
(`0` = empty), then `K` inequality lines `r1 c1 r2 c2` meaning
`grid[r1][c1] < grid[r2][c2]`. Output: the solved grid per puzzle,
space-separated rows.

## Approach

- **Bitmask domains** — each cell's candidates are one small int
  (bit `v` = value `v+1` still possible), with precomputed
  popcount / lowest-bit / highest-bit / keep-above / keep-below tables.
- **Queue propagation** — a cell whose domain shrinks is queued once
  (in-queue flags avoid duplicate work). Processing it removes a
  singleton's value from all row/column peers and trims inequality
  neighbours by its current min/max. For a strict `<` those bound trims
  are exactly arc consistency, and they propagate through chains of
  still-empty cells.
- **Hidden singles** — after the queue drains, each row/column that
  changed is scanned with two bitmasks (values seen once / seen twice);
  a value fitting in exactly one cell of a unit is assigned there and
  propagation resumes. On minimal-clue puzzles this cuts the search
  tree by roughly an order of magnitude versus singleton propagation
  alone.
- **MRV branching** — branch on the unfilled cell with the fewest
  candidates, ties broken by inequality degree, and try values
  least-constraining first (most candidates left in inequality
  neighbours, fewest peers still able to take the value). A branch
  copies the domain list (at most 64 small ints), so backtracking
  needs no trail/undo bookkeeping.
- **Fast I/O** — the whole input is parsed with one `map(int, split())`
  pass and the output is built with a single join.
