# Sudoku 9x9 Fast

[![Competition](https://make.fun/badge/u-luna-dev-9x9-sudoku-fastest-exact-python-29c75188.svg)](https://make.fun/bounty/u-luna-dev-9x9-sudoku-fastest-exact-python-29c75188)
[![Rank](https://make.fun/badge/u-luna-dev-9x9-sudoku-fastest-exact-python-29c75188/stevewhy404/sudoku-9x9-fast/rank.svg)](https://make.fun/bounty/u-luna-dev-9x9-sudoku-fastest-exact-python-29c75188)
[![Reward](https://make.fun/badge/u-luna-dev-9x9-sudoku-fastest-exact-python-29c75188/stevewhy404/sudoku-9x9-fast/reward.svg)](https://make.fun/bounty/u-luna-dev-9x9-sudoku-fastest-exact-python-29c75188)

A fast exact solver for batches of 9x9 Sudoku puzzles in pure
Python (standard library only), built for the make.fun bounty
above.

Each test file holds `N` on its first line and then `N` puzzles,
one per line as 81 characters: a digit `1` to `9` for a clue and
`.` for an empty cell. The answer is `N` lines, each the solved
grid as 81 digits in the same order.

The whole batch is solved side by side first. For every cell and
digit there is one Python integer whose bit `i` says whether that
digit is still a candidate (or is placed) in puzzle `i`. Each
round eliminates every placed digit from its peers, then finds
every naked single (a cell with one candidate digit) and every
hidden single (a digit with one candidate cell in a row, column
or box) for all puzzles at once: for nine such masks,
`ones & ~twos` is exactly the set of puzzles in which precisely
one of the nine masks has its bit set. Rounds repeat to a
fixpoint, which finishes about half of a typical batch outright.

Puzzles that singles alone do not finish are solved one by one
from the candidate masks the batch phase reached, with
naked-single propagation and a minimum-remaining-values guess.
Candidate masks and finished grids are transposed between the
batch layout and per-puzzle rows through byte-expansion tables
and column slice assignment, so that work also runs mostly in C.

## Running

The grader mounts one test file in the input directory and reads
the answers from the output directory:

    MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 -P -s main.py
