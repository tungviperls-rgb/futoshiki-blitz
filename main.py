#!/usr/bin/env python3
"""Fast exact Futoshiki solver (standard library only).

Input format (batch):
    T
    For each puzzle:
        N K
        N rows of N integers (0 = empty, 1..N = given)
        K lines "r1 c1 r2 c2" (0-indexed) meaning grid[r1][c1] < grid[r2][c2]
Each row and column must contain 1..N exactly once; the solution is unique.

Modes:
    * If MAKEFUN_INPUT_DIR is set (or /input contains *.in files), every
      <id>.in file is solved into <id>.out in the output directory
      (MAKEFUN_OUTPUT_DIR, default /output).
    * Otherwise stdin is read and the solutions are written to stdout.

Solver: bitmask domains with trail-based depth-first search (no domain
copying; every reduction is recorded on two parallel trail lists and
undone in place).  Propagation is queue-driven and combines
    * singleton elimination over row/column peers,
    * inequality bound pruning (successors must exceed a cell's minimum,
      predecessors must stay below its maximum), seeded by static
      longest-chain bounds, and
    * hidden singles, detected with a seen/twice bit trick and scanned
      only in units dirtied since the previous scan.
Branching picks the minimum-remaining-values cell, breaking ties toward
the cell with the most inequality neighbours, and tries values from
largest to smallest.  Board structures (peers, units, interval masks)
are cached per board size.
"""

import os
import sys

sys.setrecursionlimit(10000)

_structures = {}
_DIGITS = ("0", "1", "2", "3", "4", "5", "6", "7", "8", "9")


def _board(n):
    """Cached peers, units, unit-membership bits and interval masks."""
    got = _structures.get(n)
    if got is not None:
        return got
    units = [tuple(r * n + c for c in range(n)) for r in range(n)]
    units += [tuple(r * n + c for r in range(n)) for c in range(n)]
    peers = []
    for r in range(n):
        for c in range(n):
            peers.append(tuple(
                [r * n + cc for cc in range(n) if cc != c]
                + [rr * n + c for rr in range(n) if rr != r]
            ))
    unit_bits = [(1 << r) | (1 << (n + c)) for r in range(n) for c in range(n)]
    cell_bits = [1 << a for a in range(n * n)]
    # interval[lo * n + hi] = bitmask of values lo..hi (0-based).
    interval = [((1 << (hi + 1)) - 1) ^ ((1 << lo) - 1)
                for lo in range(n) for hi in range(n)]
    got = (peers, units, unit_bits, cell_bits, interval)
    _structures[n] = got
    return got


def solve_one(n, grid, ineqs):
    """Solve one puzzle. grid is a flat list of n*n ints (0 = empty)."""
    total = n * n
    succ = [None] * total
    pred = [None] * total
    edge_a = []
    edge_b = []
    for r1, c1, r2, c2 in ineqs:
        a = r1 * n + c1
        b = r2 * n + c2
        edge_a.append(a)
        edge_b.append(b)
        if succ[a] is None:
            succ[a] = [b]
        else:
            succ[a].append(b)
        if pred[b] is None:
            pred[b] = [a]
        else:
            pred[b].append(a)

    # Static bounds from longest inequality chains, by relaxation over
    # the edges (chain length is at most n - 1 on a solvable puzzle).
    lo = [0] * total
    hi = [n - 1] * total
    for _ in range(n):
        changed = False
        for a, b in zip(edge_a, edge_b):
            if lo[b] < lo[a] + 1:
                lo[b] = lo[a] + 1
                changed = True
            if hi[a] > hi[b] - 1:
                hi[a] = hi[b] - 1
                changed = True
        if not changed:
            break

    peers, units, unit_bits, cell_bits, interval = _board(n)
    dom = [0] * total
    givens = []
    for a in range(total):
        g = grid[a]
        if g:
            dom[a] = 1 << (g - 1)
            givens.append(a)
        elif lo[a] <= hi[a]:
            dom[a] = interval[lo[a] * n + hi[a]]
    degree = [(len(succ[a]) if succ[a] else 0)
              + (len(pred[a]) if pred[a] else 0) for a in range(total)]
    full = (1 << n) - 1
    trail_cell = []
    trail_old = []

    def propagate(queue, root=False):
        """Propagate reductions from queue in place; False on conflict.

        Every domain change is pushed on the trail so the caller can
        undo back to a saved mark.  At the root only the givens need
        queueing (static bounds already encode the inequality limits
        of untouched cells), but every unit starts dirty so hidden
        singles are checked everywhere once.
        """
        in_queue = 0
        for a in queue:
            in_queue |= cell_bits[a]
        if root:
            dirty = (1 << (2 * n)) - 1
        else:
            dirty = 0
            for a in queue:
                dirty |= unit_bits[a]
        while True:
            while queue:
                a = queue.pop()
                in_queue &= ~cell_bits[a]
                da = dom[a]
                if da == 0:
                    return False
                if da & (da - 1) == 0:
                    # Singleton: no peer may hold the same value.
                    for p in peers[a]:
                        dp = dom[p]
                        if dp & da:
                            nd = dp & ~da
                            if nd == 0:
                                return False
                            trail_cell.append(p)
                            trail_old.append(dp)
                            dom[p] = nd
                            dirty |= unit_bits[p]
                            bp = cell_bits[p]
                            if not in_queue & bp:
                                in_queue |= bp
                                queue.append(p)
                sa = succ[a]
                if sa:
                    # Successors must exceed min(a).
                    keep = ~((1 << ((da & -da).bit_length())) - 1)
                    for b in sa:
                        db = dom[b]
                        nb = db & keep
                        if nb != db:
                            if nb == 0:
                                return False
                            trail_cell.append(b)
                            trail_old.append(db)
                            dom[b] = nb
                            dirty |= unit_bits[b]
                            bb = cell_bits[b]
                            if not in_queue & bb:
                                in_queue |= bb
                                queue.append(b)
                pa = pred[a]
                if pa:
                    # Predecessors must stay below max(a).
                    keep = (1 << (da.bit_length() - 1)) - 1
                    for p in pa:
                        dp = dom[p]
                        nd = dp & keep
                        if nd != dp:
                            if nd == 0:
                                return False
                            trail_cell.append(p)
                            trail_old.append(dp)
                            dom[p] = nd
                            dirty |= unit_bits[p]
                            bp = cell_bits[p]
                            if not in_queue & bp:
                                in_queue |= bp
                                queue.append(p)
            if not dirty:
                return True
            # Hidden singles in dirtied units: a value present in the
            # unit's domains but never twice has exactly one home.
            pending = dirty
            dirty = 0
            while pending:
                lsb = pending & -pending
                unit = units[lsb.bit_length() - 1]
                pending ^= lsb
                seen = 0
                twice = 0
                for cell in unit:
                    d = dom[cell]
                    twice |= seen & d
                    seen |= d
                if seen != full:
                    return False
                singles = seen & ~twice
                while singles:
                    bit = singles & -singles
                    singles ^= bit
                    for cell in unit:
                        if dom[cell] & bit:
                            if dom[cell] != bit:
                                trail_cell.append(cell)
                                trail_old.append(dom[cell])
                                dom[cell] = bit
                                dirty |= unit_bits[cell]
                                bc = cell_bits[cell]
                                if not in_queue & bc:
                                    in_queue |= bc
                                    queue.append(cell)
                            break
            if not queue and not dirty:
                return True

    if not propagate(list(givens), root=True):
        return None

    def search():
        # Minimum remaining values; ties go to the most constrained
        # cell (largest inequality degree).
        best = -1
        best_key = 1 << 30
        for a in range(total):
            cnt = dom[a].bit_count()
            if cnt == 0:
                return False
            if cnt > 1:
                key = (cnt << 6) - degree[a]
                if key < best_key:
                    best_key = key
                    best = a
        if best < 0:
            return True
        # Largest value first, extracted straight from the bitmask so
        # branching allocates no value list.
        m = dom[best]
        while m:
            bit = 1 << (m.bit_length() - 1)
            m ^= bit
            mark = len(trail_cell)
            trail_cell.append(best)
            trail_old.append(dom[best])
            dom[best] = bit
            if propagate([best]) and search():
                return True
            while len(trail_cell) > mark:
                dom[trail_cell.pop()] = trail_old.pop()
        return False

    if not search():
        return None
    return [[dom[r * n + c].bit_length() for c in range(n)] for r in range(n)]


def solve_text(text):
    if isinstance(text, str):
        text = text.encode()
    data = list(map(int, text.split()))
    if not data:
        return ""
    pos = 1
    out_lines = []
    digits = _DIGITS
    for _ in range(data[0]):
        n = data[pos]
        k = data[pos + 1]
        pos += 2
        grid = data[pos:pos + n * n]
        pos += n * n
        ineqs = []
        for _ in range(k):
            ineqs.append((data[pos], data[pos + 1], data[pos + 2], data[pos + 3]))
            pos += 4
        solved = solve_one(n, grid, ineqs)
        for row in solved:
            out_lines.append(" ".join(digits[v] for v in row))
    return "\n".join(out_lines) + ("\n" if out_lines else "")


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR")
    if not in_dir and os.path.isdir("/input"):
        try:
            if any(name.endswith(".in") for name in os.listdir("/input")):
                in_dir = "/input"
                out_dir = out_dir or "/output"
        except OSError:
            pass
    if in_dir and os.path.isdir(in_dir):
        out_dir = out_dir or "/output"
        os.makedirs(out_dir, exist_ok=True)
        for name in sorted(os.listdir(in_dir)):
            if not name.endswith(".in"):
                continue
            with open(os.path.join(in_dir, name), "rb") as fh:
                result = solve_text(fh.read())
            out_path = os.path.join(out_dir, name[:-3] + ".out")
            with open(out_path, "w", encoding="utf-8") as fh:
                fh.write(result)
        return
    sys.stdout.write(solve_text(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
