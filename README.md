[![make.fun · u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/Hachiko66/futoshiki-blitz/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/Hachiko66/futoshiki-blitz/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

# Futoshiki Blitz Solver

Fast Python solver for Futoshiki (Latin-square grids with inequality
clues), built for the make.fun Futoshiki Blitz bounty.

## Approach

- Bitmask candidate domains per cell.
- Queue-driven propagation: a solved cell leaves its row/column, and
  each inequality pushes the other cell's bound.
- Hidden singles and naked pairs on dirty rows/columns (bit tricks
  over the unit's masks).
- Static bounds from inequality chains seed the initial domains.
- MRV branching with inequality-degree tie-break.
- If a grid's search exceeds a small node budget, it restarts from
  root singleton-consistency probing: every candidate value is tried
  under propagation and contradictions are eliminated to a fixed
  point, which collapses the hardest minimal-clue grids.

## Usage

Reads the single batch file in `/input` and writes the solved grids to
`/output/<id>.out`. When `/input` is absent it reads stdin and writes
stdout, for local testing:

```sh
python3 main.py < sample.txt
```

## License

MIT
