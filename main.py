#!/usr/bin/env python3
"""Futoshiki Blitz solver.

Approach
--------
Each cell keeps a domain as a small int bitmask (bit v set means value
v+1 is still possible).  Search is depth-first with three cheap but
strong ingredients, all in plain Python integers:

* Queue propagation.  Whenever a domain shrinks, the cell is queued
  once (an in-queue flag avoids duplicate work).  Processing a cell
  applies, in one pass:
    - if it is a singleton, that value is removed from every row /
      column peer;
    - for each inequality  cell < other, ``other`` loses every value
      <= min(cell); for each inequality  other < cell, ``other``
      loses every value >= max(cell).  For a strict "<" constraint
      these two bound trims are exactly arc consistency, and because
      they use the current min/max they also propagate through chains
      of still-empty cells (a < b < c forces a <= N-2, etc.).
* Hidden singles.  After the queue drains, rows/columns whose cells
  changed since the last scan ("dirty" units -- rescanning an
  unchanged unit could not find anything new) are checked with two
  bitmasks: values seen once and values seen twice.  A value that
  fits in exactly one cell of a unit is assigned there and propagation
  resumes.  This catches forced placements that singleton removal
  alone cannot see; on generated minimal-clue puzzles it cut the
  search tree roughly tenfold versus singleton propagation alone.
* Branching on the unfilled cell with the fewest candidates (MRV),
  ties broken by inequality degree (most constrained first).  Values
  are tried least-constraining first: the score of a value is how
  many candidates it leaves in inequality neighbours, minus how many
  row/column peers could still take it.  A branch copies the domain
  list (at most 64 small ints), so backtracking is just discarding
  the copy -- no trail/undo bookkeeping.

Input/output follow the kit contract: read the single file in
$MAKEFUN_INPUT_DIR (default /input), write the matching .out file in
$MAKEFUN_OUTPUT_DIR (default /output); with no input file, read stdin
and write stdout (handy for local samples).
"""

import os
import sys

# --- Precomputed tables for domain masks (N <= 8, so masks < 256) ---
POPCOUNT = [bin(m).count("1") for m in range(256)]
# Index (0-based value) of the lowest / highest set bit.
LOWEST = [(m & -m).bit_length() - 1 if m else 0 for m in range(256)]
HIGHEST = [m.bit_length() - 1 for m in range(256)]
# KEEP_GT[k]: bits with value-index > k.  KEEP_LT[k]: bits < k.
KEEP_GT = [0xFF & ~((1 << (k + 1)) - 1) for k in range(8)]
KEEP_LT = [(1 << k) - 1 for k in range(8)]
# Values of a mask as a tuple of bits, for branching.
BITS = [tuple(1 << v for v in range(8) if m >> v & 1) for m in range(256)]

_GEOMETRY = {}


def _geometry(n):
    """Peers, units, and each cell's row/column unit indices, for size n."""
    geo = _GEOMETRY.get(n)
    if geo is None:
        peers = []
        for r in range(n):
            for c in range(n):
                peers.append(tuple(
                    [r * n + cc for cc in range(n) if cc != c]
                    + [rr * n + c for rr in range(n) if rr != r]
                ))
        units = [tuple(r * n + c for c in range(n)) for r in range(n)]
        units += [tuple(r * n + c for r in range(n)) for c in range(n)]
        unit_row = tuple(i // n for i in range(n * n))
        unit_col = tuple(n + i % n for i in range(n * n))
        geo = (tuple(peers), tuple(units), unit_row, unit_col)
        _GEOMETRY[n] = geo
    return geo


def _propagate(dom, peers, units, unit_row, unit_col,
               greater, lesser, stack, full):
    """Propagate domain reductions in ``dom`` (modified in place).

    ``greater[i]`` lists cells that must be > cell i, ``lesser[i]``
    lists cells that must be < cell i.  ``stack`` holds the cells whose
    domains have just changed; every other cell is assumed already
    propagated and every unit already scanned, which is what makes the
    dirty-unit tracking below sound.  Returns False on contradiction.

    The dirty-marking of a changed cell's two units is inlined at each
    change site instead of being a helper call: it runs for every
    domain reduction, and inlining measured noticeably faster.
    """
    in_queue = bytearray(len(dom))
    dirty_flag = bytearray(len(units))
    dirty = []
    dirty_append = dirty.append
    stack_append = stack.append
    stack_pop = stack.pop
    for i in stack:
        in_queue[i] = 1
        u = unit_row[i]
        if not dirty_flag[u]:
            dirty_flag[u] = 1
            dirty_append(u)
        u = unit_col[i]
        if not dirty_flag[u]:
            dirty_flag[u] = 1
            dirty_append(u)
    lowest = LOWEST
    highest = HIGHEST
    keep_gt = KEEP_GT
    keep_lt = KEEP_LT

    while True:
        while stack:
            i = stack_pop()
            in_queue[i] = 0
            d = dom[i]
            if d & (d - 1) == 0:  # singleton: remove from peers
                not_d = ~d
                for p in peers[i]:
                    pd = dom[p]
                    if pd & d:
                        nd = pd & not_d
                        if nd == 0:
                            return False
                        dom[p] = nd
                        u = unit_row[p]
                        if not dirty_flag[u]:
                            dirty_flag[u] = 1
                            dirty_append(u)
                        u = unit_col[p]
                        if not dirty_flag[u]:
                            dirty_flag[u] = 1
                            dirty_append(u)
                        if not in_queue[p]:
                            in_queue[p] = 1
                            stack_append(p)
            # Inequality bounds: neighbours above i must exceed min(i),
            # neighbours below i must stay under max(i).
            above = greater[i]
            if above:
                keep = keep_gt[lowest[d]]
                for p in above:
                    pd = dom[p]
                    nd = pd & keep
                    if nd != pd:
                        if nd == 0:
                            return False
                        dom[p] = nd
                        u = unit_row[p]
                        if not dirty_flag[u]:
                            dirty_flag[u] = 1
                            dirty_append(u)
                        u = unit_col[p]
                        if not dirty_flag[u]:
                            dirty_flag[u] = 1
                            dirty_append(u)
                        if not in_queue[p]:
                            in_queue[p] = 1
                            stack_append(p)
            below = lesser[i]
            if below:
                keep = keep_lt[highest[d]]
                for p in below:
                    pd = dom[p]
                    nd = pd & keep
                    if nd != pd:
                        if nd == 0:
                            return False
                        dom[p] = nd
                        u = unit_row[p]
                        if not dirty_flag[u]:
                            dirty_flag[u] = 1
                            dirty_append(u)
                        u = unit_col[p]
                        if not dirty_flag[u]:
                            dirty_flag[u] = 1
                            dirty_append(u)
                        if not in_queue[p]:
                            in_queue[p] = 1
                            stack_append(p)

        # Queue drained: look for hidden singles in dirty units only.
        changed = False
        scan = dirty[:]
        for u in dirty:
            dirty_flag[u] = 0
        dirty.clear()
        for u in scan:
            unit = units[u]
            seen_once = 0
            seen_twice = 0
            for i in unit:
                d = dom[i]
                seen_twice |= seen_once & d
                seen_once |= d
            if seen_once != full:
                return False  # some value has nowhere to go in this unit
            hidden = seen_once & ~seen_twice
            while hidden:
                bit = hidden & -hidden
                hidden ^= bit
                for i in unit:
                    if dom[i] & bit:
                        if dom[i] != bit:
                            dom[i] = bit
                            changed = True
                            uu = unit_row[i]
                            if not dirty_flag[uu]:
                                dirty_flag[uu] = 1
                                dirty_append(uu)
                            uu = unit_col[i]
                            if not dirty_flag[uu]:
                                dirty_flag[uu] = 1
                                dirty_append(uu)
                            if not in_queue[i]:
                                in_queue[i] = 1
                                stack_append(i)
                        break
        if not changed:
            return True
        # else loop: propagate the new singletons, then rescan the
        # units they dirtied.


def _search(dom, peers, units, unit_row, unit_col,
            greater, lesser, weight, full):
    """Depth-first search; ``dom`` is already propagated.

    ``weight[i]`` is cell i's inequality degree, the MRV tie-break.
    Returns a solved domain list, or None if this branch is dead.
    """
    popcount = POPCOUNT
    # Pick the branching cell: fewest candidates, then highest
    # inequality degree.  A 2-candidate cell of maximum degree cannot
    # be beaten, so the scan stops there instead of walking the grid.
    max_weight = max(weight)
    best = -1
    best_size = 9
    best_weight = -1
    for i, d in enumerate(dom):
        size = popcount[d]
        if 1 < size < best_size or (
            size == best_size and weight[i] > best_weight
        ):
            best = i
            best_size = size
            best_weight = weight[i]
            if size == 2 and best_weight == max_weight:
                break
    if best < 0:
        return dom  # every cell is a singleton: solved

    # Order values least-constraining first (see module docstring).
    scored = []
    for bit in BITS[dom[best]]:
        v = LOWEST[bit]
        score = 0
        for p in greater[best]:
            score += popcount[dom[p] & KEEP_GT[v]]
        for p in lesser[best]:
            score += popcount[dom[p] & KEEP_LT[v]]
        for p in peers[best]:
            if dom[p] & bit:
                score -= 1
        scored.append((-score, bit))
    scored.sort()

    for _, bit in scored:
        child = dom[:]
        child[best] = bit
        if _propagate(child, peers, units, unit_row, unit_col,
                      greater, lesser, [best], full):
            solved = _search(child, peers, units, unit_row, unit_col,
                             greater, lesser, weight, full)
            if solved is not None:
                return solved
    return None


def solve_one(n, givens, inequalities):
    """Solve one puzzle.  ``givens`` is a flat list of N*N ints
    (0 = empty), ``inequalities`` a list of (smaller, larger) flat
    cell indices.  Returns a flat list of solved values 1..N,
    or None if the puzzle has no solution."""
    peers, units, unit_row, unit_col = _geometry(n)
    full = (1 << n) - 1
    greater = [[] for _ in range(n * n)]
    lesser = [[] for _ in range(n * n)]
    weight = [0] * (n * n)
    for a, b in inequalities:
        greater[a].append(b)
        lesser[b].append(a)
        weight[a] += 1
        weight[b] += 1
    greater = [tuple(cells) for cells in greater]
    lesser = [tuple(cells) for cells in lesser]
    dom = [1 << (g - 1) if g else full for g in givens]
    # Only givens and inequality endpoints can trigger anything at the
    # root: an untouched empty cell is neither a singleton nor an
    # inequality bound, and a unit containing none of these cells is
    # all-full, so it needs no hidden-single scan either.
    initial = sorted(
        {i for i, g in enumerate(givens) if g}
        | {cell for pair in inequalities for cell in pair}
    )
    if not _propagate(dom, peers, units, unit_row, unit_col,
                      greater, lesser, initial, full):
        return None
    solved = _search(dom, peers, units, unit_row, unit_col,
                     greater, lesser, weight, full)
    if solved is None:
        return None
    return [LOWEST[d] + 1 for d in solved]


# Solved rows repeat across a batch (each is a permutation of 1..N),
# so their text is cached instead of re-joining ints every time.
_ROW_TEXT = {}


def _row_text(row):
    text = _ROW_TEXT.get(row)
    if text is None:
        text = " ".join(map(str, row))
        _ROW_TEXT[row] = text
    return text


def solve_text(data):
    """Parse the whole input (bytes) and return the output text."""
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    pos = 1
    out_lines = []
    for _ in range(nums[0]):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        nn = n * n
        givens = nums[pos:pos + nn]
        pos += nn
        inequalities = []
        for _ in range(k):
            r1, c1, r2, c2 = nums[pos:pos + 4]
            pos += 4
            inequalities.append((r1 * n + c1, r2 * n + c2))
        solved = solve_one(n, givens, inequalities)
        for r in range(n):
            out_lines.append(_row_text(tuple(solved[r * n:(r + 1) * n])))
    return "\n".join(out_lines) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    names = []
    if os.path.isdir(in_dir):
        names = sorted(
            name for name in os.listdir(in_dir)
            if os.path.isfile(os.path.join(in_dir, name))
        )
    if not names:
        # Local sample mode: stdin -> stdout.
        sys.stdout.write(solve_text(sys.stdin.buffer.read()))
        return
    os.makedirs(out_dir, exist_ok=True)
    for name in names:
        with open(os.path.join(in_dir, name), "rb") as fh:
            result = solve_text(fh.read())
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        with open(os.path.join(out_dir, out_name), "w") as fh:
            fh.write(result)


if __name__ == "__main__":
    main()
