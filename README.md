# Futoshiki Blitz Solver

[![make.fun bounty](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/maelaozera/futoshiki-blitz-solver/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/maelaozera/futoshiki-blitz-solver/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

A fast batch solver for Futoshiki puzzles: fill each N by N grid with
the numbers 1 to N so every row and column holds each number once,
every given number is kept, and every inequality holds.

## Approach

Each cell keeps its candidate values as a bitmask. A work queue
propagates every shrinkage of a domain:

- a cell reduced to a single value removes that value from its row
  and column;
- an inequality `a < b` trims `b` to values above the smallest value
  `a` can still take and trims `a` to values below the largest value
  `b` can still take, so bounds travel through empty cells along
  inequality chains instead of only being checked against filled
  cells;
- when the queue drains, hidden singles are placed: a value that
  fits in only one cell of a row or column is forced into that cell.
  Only rows and columns containing a shrunken cell are rescanned.

Search then branches on the cell with the fewest candidates left
(MRV), trying its values smallest first, on a copy of the mask list.
Per-size tables (peers, units, bound masks) are built once and shared
by every puzzle of that size in the batch, and the whole batch is
parsed from bytes in one pass. The hidden-single step is what keeps
the search tree small on puzzles with few givens: without it the same
solver needs roughly three times as long on locally generated
clue-minimal 8 by 8 batches.

## Running

In grading the program reads the batch from `/input/<id>.in` (or
`$MAKEFUN_INPUT_DIR`) and writes the solved grids to
`/output/<id>.out` (or `$MAKEFUN_OUTPUT_DIR`). Run by hand with no
input directory present, it reads standard input and writes standard
output:

    python3 main.py < sample.txt
