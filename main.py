"""Fast exact solver for batches of 9x9 Sudoku puzzles.

The whole batch is solved side by side first.  For every cell and
digit there is one Python integer whose bit ``i`` says whether that
digit is still a candidate (or is placed) in puzzle ``i``.  Naked
and hidden singles for thousands of puzzles are therefore found
with a few hundred big-integer operations per round instead of a
Python loop over every puzzle.

Puzzles that singles alone do not finish are then solved one by
one with naked-single propagation and a minimum-remaining-values
guess, starting from the candidate masks the batch phase reached.
"""

import os
import sys

sys.setrecursionlimit(10000)

# The 27 units: 9 rows, 9 columns and 9 boxes, as cell indices 0..80.
UNITS = []
for _r in range(9):
    UNITS.append(tuple(_r * 9 + _c for _c in range(9)))
for _c in range(9):
    UNITS.append(tuple(_r * 9 + _c for _r in range(9)))
for _br in range(0, 9, 3):
    for _bc in range(0, 9, 3):
        UNITS.append(tuple((_br + _dr) * 9 + _bc + _dc
                           for _dr in range(3) for _dc in range(3)))

# Flat candidate index of a cell/digit pair is cell * 9 + digit.
# For each unit and digit, the flat indices of its nine cells.
UNIT_DIGIT_IDX = [tuple(cell * 9 + d for cell in unit)
                  for unit in UNITS for d in range(9)]

# The three unit numbers each cell belongs to.
CELL_UIS = [[] for _ in range(81)]
for _ui, _unit in enumerate(UNITS):
    for _cell in _unit:
        CELL_UIS[_cell].append(_ui)
CELL_UIS = [tuple(uis) for uis in CELL_UIS]

# The 20 peers of each cell.
PEERS = [set() for _ in range(81)]
for _unit in UNITS:
    for _cell in _unit:
        PEERS[_cell].update(_unit)
PEERS = [tuple(sorted(peers - {cell})) for cell, peers in enumerate(PEERS)]

# Digit (0..8) of a one-bit candidate mask.
BIT_DIGIT = [0] * 512
for _d in range(9):
    BIT_DIGIT[1 << _d] = _d

# Expand one packed byte to eight 0/1 bytes, least significant first.
EXPAND = [bytes((i >> k) & 1 for k in range(8)) for i in range(256)]


def propagate_batch(cand, placed):
    """Run naked and hidden singles on the whole batch to a fixpoint.

    ``cand`` and ``placed`` are flat lists of 729 puzzle-bit masks.
    ``cand`` is mutated; the final ``placed`` list is returned.
    Each round first eliminates every placed digit from its peers
    (and the other digits from its own cell), then detects every
    naked single (a cell with one candidate digit) and every hidden
    single (a digit with one candidate cell in a unit).  For a set
    of nine masks, ``ones & ~twos`` is exactly the set of puzzles
    in which precisely one of the nine masks has its bit set.
    """
    while True:
        # Digit presence per unit: unit_placed[unit * 9 + digit].
        unit_placed = [0] * 243
        for ui, unit in enumerate(UNITS):
            up0 = up1 = up2 = up3 = up4 = up5 = up6 = up7 = up8 = 0
            for cell in unit:
                b = cell * 9
                up0 |= placed[b]
                up1 |= placed[b + 1]
                up2 |= placed[b + 2]
                up3 |= placed[b + 3]
                up4 |= placed[b + 4]
                up5 |= placed[b + 5]
                up6 |= placed[b + 6]
                up7 |= placed[b + 7]
                up8 |= placed[b + 8]
            base = ui * 9
            unit_placed[base] = up0
            unit_placed[base + 1] = up1
            unit_placed[base + 2] = up2
            unit_placed[base + 3] = up3
            unit_placed[base + 4] = up4
            unit_placed[base + 5] = up5
            unit_placed[base + 6] = up6
            unit_placed[base + 7] = up7
            unit_placed[base + 8] = up8

        # Eliminate placed digits from peers and other digits
        # from the placed cell itself.
        for cell in range(81):
            u0, u1, u2 = CELL_UIS[cell]
            b = cell * 9
            b0 = u0 * 9
            b1 = u1 * 9
            b2 = u2 * 9
            any_place = (placed[b] | placed[b + 1] | placed[b + 2] |
                         placed[b + 3] | placed[b + 4] | placed[b + 5] |
                         placed[b + 6] | placed[b + 7] | placed[b + 8])
            for d in range(9):
                pr = placed[b + d]
                elim = (unit_placed[b0 + d] | unit_placed[b1 + d] |
                        unit_placed[b2 + d]) & ~pr
                cand[b + d] &= ~(elim | (any_place & ~pr))

        new_placed = [0] * 729

        # Naked singles: one candidate digit in a cell.
        for cell in range(81):
            b = cell * 9
            x0 = cand[b]
            x1 = cand[b + 1]
            x2 = cand[b + 2]
            x3 = cand[b + 3]
            x4 = cand[b + 4]
            x5 = cand[b + 5]
            x6 = cand[b + 6]
            x7 = cand[b + 7]
            x8 = cand[b + 8]
            ones = x0
            twos = 0
            twos |= ones & x1
            ones |= x1
            twos |= ones & x2
            ones |= x2
            twos |= ones & x3
            ones |= x3
            twos |= ones & x4
            ones |= x4
            twos |= ones & x5
            ones |= x5
            twos |= ones & x6
            ones |= x6
            twos |= ones & x7
            ones |= x7
            twos |= ones & x8
            ones |= x8
            single = ones & ~twos
            if single:
                new_placed[b] = x0 & single
                new_placed[b + 1] = x1 & single
                new_placed[b + 2] = x2 & single
                new_placed[b + 3] = x3 & single
                new_placed[b + 4] = x4 & single
                new_placed[b + 5] = x5 & single
                new_placed[b + 6] = x6 & single
                new_placed[b + 7] = x7 & single
                new_placed[b + 8] = x8 & single

        # Hidden singles: one candidate cell for a digit in a unit.
        for idxs in UNIT_DIGIT_IDX:
            i0, i1, i2, i3, i4, i5, i6, i7, i8 = idxs
            x0 = cand[i0]
            x1 = cand[i1]
            x2 = cand[i2]
            x3 = cand[i3]
            x4 = cand[i4]
            x5 = cand[i5]
            x6 = cand[i6]
            x7 = cand[i7]
            x8 = cand[i8]
            ones = x0
            twos = 0
            twos |= ones & x1
            ones |= x1
            twos |= ones & x2
            ones |= x2
            twos |= ones & x3
            ones |= x3
            twos |= ones & x4
            ones |= x4
            twos |= ones & x5
            ones |= x5
            twos |= ones & x6
            ones |= x6
            twos |= ones & x7
            ones |= x7
            twos |= ones & x8
            ones |= x8
            hidden = ones & ~twos
            if hidden:
                m = x0 & hidden
                if m:
                    new_placed[i0] |= m
                m = x1 & hidden
                if m:
                    new_placed[i1] |= m
                m = x2 & hidden
                if m:
                    new_placed[i2] |= m
                m = x3 & hidden
                if m:
                    new_placed[i3] |= m
                m = x4 & hidden
                if m:
                    new_placed[i4] |= m
                m = x5 & hidden
                if m:
                    new_placed[i5] |= m
                m = x6 & hidden
                if m:
                    new_placed[i6] |= m
                m = x7 & hidden
                if m:
                    new_placed[i7] |= m
                m = x8 & hidden
                if m:
                    new_placed[i8] |= m

        if new_placed == placed:
            return placed
        placed = new_placed


def solved_mask(placed, alive):
    """Puzzles in ``alive`` whose placed grid is complete and valid.

    A complete grid with no digit placed twice in a cell and no
    digit placed twice in a unit is a valid Sudoku solution; the
    batch phase only ever places candidate digits, so the clues
    are respected.
    """
    solved = alive
    contra = 0
    for cell in range(81):
        b = cell * 9
        any_place = 0
        ones = 0
        twos = 0
        for d in range(9):
            x = placed[b + d]
            any_place |= x
            twos |= ones & x
            ones |= x
        solved &= any_place
        contra |= twos
    for idxs in UNIT_DIGIT_IDX:
        ones = 0
        twos = 0
        for idx in idxs:
            x = placed[idx]
            twos |= ones & x
            ones |= x
        contra |= twos
    return solved & ~contra


def digit_columns(placed, count):
    """One bytes object per cell: the placed digit character of
    each puzzle in that cell (0 where no digit is placed)."""
    packed_len = (count + 7) // 8
    columns = []
    for cell in range(81):
        acc = 0
        b = cell * 9
        for d in range(9):
            mask = placed[b + d]
            if mask:
                expanded = b"".join(
                    map(EXPAND.__getitem__,
                        mask.to_bytes(packed_len, "little")))[:count]
                acc += int.from_bytes(expanded, "little") * (49 + d)
        columns.append(acc.to_bytes(count, "little"))
    return columns


def candidate_columns(cand, count):
    """Candidate masks transposed to one byte per puzzle per cell.

    Returns (low, high): low[cell][i] holds candidate bits for
    digits 1..8 of puzzle i, high[cell][i] is 1 when digit 9 is
    still a candidate.
    """
    packed_len = (count + 7) // 8
    low_columns = []
    high_columns = []
    for cell in range(81):
        acc_low = 0
        acc_high = 0
        b = cell * 9
        for d in range(9):
            mask = cand[b + d]
            if mask:
                expanded = b"".join(
                    map(EXPAND.__getitem__,
                        mask.to_bytes(packed_len, "little")))[:count]
                value = int.from_bytes(expanded, "little")
                if d < 8:
                    acc_low += value << d
                else:
                    acc_high += value
        low_columns.append(acc_low.to_bytes(count, "little"))
        high_columns.append(acc_high.to_bytes(count, "little"))
    return low_columns, high_columns


def propagate_naked(cand, queue):
    """Place queued digits in one puzzle, propagating naked singles.

    ``cand`` is a list of 81 candidate masks; queue entries encode
    a placement as cell * 16 + digit.  Returns False on a
    contradiction.
    """
    peers = PEERS
    bit_digit = BIT_DIGIT
    while queue:
        code = queue.pop()
        cell = code >> 4
        bit = 1 << (code & 15)
        if not cand[cell] & bit:
            return False
        cand[cell] = bit
        for peer in peers[cell]:
            mask = cand[peer]
            if mask & bit:
                if mask == bit:
                    return False
                mask &= ~bit
                cand[peer] = mask
                if mask == 0:
                    return False
                if mask & (mask - 1) == 0:
                    queue.append((peer << 4) | bit_digit[mask])
    return True


def search(cand):
    """Solve one puzzle from its candidate masks, or return None."""
    best = -1
    best_count = 10
    best_mask = 0
    for cell, mask in enumerate(cand):
        if mask & (mask - 1):
            count = mask.bit_count()
            if count < best_count:
                best = cell
                best_count = count
                best_mask = mask
                if count == 2:
                    break
    if best == -1:
        return cand
    mask = best_mask
    while mask:
        bit = mask & -mask
        mask ^= bit
        trial = cand[:]
        if propagate_naked(trial, [(best << 4) | BIT_DIGIT[bit]]):
            result = search(trial)
            if result is not None:
                return result
    return None


def solve_lines(lines):
    """Return the solved grids, as bytes, for a list of puzzles."""
    count = len(lines)
    if count == 0:
        return b""
    all_puzzles = (1 << count) - 1
    cand = [all_puzzles] * 729
    placed = [0] * 729
    for pi, line in enumerate(lines):
        bit = 1 << pi
        for cell, ch in enumerate(line):
            if ch != 46:  # '.'
                placed[cell * 9 + ch - 49] |= bit

    placed = propagate_batch(cand, placed)
    solved = solved_mask(placed, all_puzzles)
    final_placed = [mask & solved for mask in placed]

    remaining = [pi for pi in range(count) if not (solved >> pi) & 1]
    tail_solutions = {}
    if remaining:
        low, high = candidate_columns(cand, count)
        for pi in remaining:
            masks = [low[cell][pi] | (high[cell][pi] << 8)
                     for cell in range(81)]
            result = search(masks)
            tail_solutions[pi] = bytes(49 + BIT_DIGIT[mask]
                                       for mask in result)

    # Assemble the output by columns, then overwrite the rows the
    # batch phase did not finish.
    out = bytearray(count * 82)
    for cell, column in enumerate(digit_columns(final_placed, count)):
        out[cell::82] = column
    out[81::82] = b"\n" * count
    for pi, solution in tail_solutions.items():
        out[pi * 82:pi * 82 + 81] = solution
    return bytes(out)


def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = sorted(name for name in os.listdir(input_dir)
                   if name.endswith(".in"))
    name = names[0]
    with open(os.path.join(input_dir, name), "rb") as handle:
        data = handle.read().splitlines()
    count = int(data[0]) if data else 0
    lines = data[1:1 + count]
    result = solve_lines(lines)
    os.makedirs(output_dir, exist_ok=True)
    out_name = name[:-3] + ".out"
    with open(os.path.join(output_dir, out_name), "wb") as handle:
        handle.write(result)


if __name__ == "__main__":
    main()
