#!/usr/bin/env python3
"""Fast exact Futoshiki solver (Python 3.13, standard library only).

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
    * Otherwise stdin is read and the solutions are written to stdout,
      e.g.  python3 main.py < sample.txt

Solver strategy (chosen per puzzle, both paths are exact):
    * Row-permutation search when the givens make row candidate lists
      small: candidates are generated from permutations of the values
      missing in each row, filtered by horizontal inequalities and by
      static inequality-chain bounds; rows are placed fewest-candidates
      first, column conflicts are tested with one packed-integer AND,
      and vertical inequalities are forward-checked against the values
      still available in the relevant column.
    * Cell-wise MRV search otherwise: bitmask domains, singleton
      propagation over row/column peers, inequality bound pruning
      (a cell's successors must exceed its minimum, its predecessors
      must stay below its maximum), hidden singles in every row/column,
      and branching on the cell with the fewest remaining values.
Static bounds from longest inequality chains (a cell with a chain of
p predecessors cannot hold a value <= p, symmetrically for successors)
prune both searches before they start.
"""

import os
import sys
from itertools import permutations

sys.setrecursionlimit(10000)

_FACTORIAL = (1, 1, 2, 6, 24, 120, 720, 5040, 40320)
_struct_cache = {}


def _structures(n):
    """Peers and units (rows + columns) for an n x n board, cached."""
    got = _struct_cache.get(n)
    if got is not None:
        return got
    peers = []
    for r in range(n):
        for c in range(n):
            ps = [r * n + cc for cc in range(n) if cc != c]
            ps += [rr * n + c for rr in range(n) if rr != r]
            peers.append(tuple(ps))
    units = [tuple(r * n + c for c in range(n)) for r in range(n)]
    units += [tuple(r * n + c for r in range(n)) for c in range(n)]
    got = (peers, units)
    _struct_cache[n] = got
    return got


def _chain_bounds(n, succ, pred):
    """Static [lo, hi] value range (0-based) per cell from inequality chains."""
    total = n * n
    lo = [-1] * total
    hi = [-1] * total

    def longest_before(a):
        v = lo[a]
        if v >= 0:
            return v
        lo[a] = 0  # guard; the graph is acyclic for solvable puzzles
        best = 0
        for p in pred[a]:
            cand = longest_before(p) + 1
            if cand > best:
                best = cand
        lo[a] = best
        return best

    def longest_after(a):
        v = hi[a]
        if v >= 0:
            return v
        hi[a] = 0
        best = 0
        for b in succ[a]:
            cand = longest_after(b) + 1
            if cand > best:
                best = cand
        hi[a] = best
        return best

    for a in range(total):
        longest_before(a)
        longest_after(a)
    # hi[a] currently counts successors; convert to a maximum value.
    return lo, [n - 1 - h for h in hi]


# ---------------------------------------------------------------------------
# Cell-wise MRV solver
# ---------------------------------------------------------------------------

def _propagate(domains, stack, n, peers, units, succ, pred):
    """Propagate domain reductions in place. Return False on contradiction."""
    in_stack = [False] * (n * n)
    for a in stack:
        in_stack[a] = True
    while True:
        while stack:
            a = stack.pop()
            in_stack[a] = False
            da = domains[a]
            if da == 0:
                return False
            if da & (da - 1) == 0:
                for p in peers[a]:
                    dp = domains[p]
                    if dp & da:
                        dp &= ~da
                        if dp == 0:
                            return False
                        domains[p] = dp
                        if not in_stack[p]:
                            in_stack[p] = True
                            stack.append(p)
            # Successors of a must exceed min(a); predecessors stay below max(a).
            low_mask = (1 << ((da & -da).bit_length())) - 1  # values <= min(a)
            for b in succ[a]:
                db = domains[b]
                nb = db & ~low_mask
                if nb != db:
                    if nb == 0:
                        return False
                    domains[b] = nb
                    if not in_stack[b]:
                        in_stack[b] = True
                        stack.append(b)
            high_mask = (1 << (da.bit_length() - 1)) - 1  # values < max(a)
            for p in pred[a]:
                dp = domains[p]
                np_ = dp & high_mask
                if np_ != dp:
                    if np_ == 0:
                        return False
                    domains[p] = np_
                    if not in_stack[p]:
                        in_stack[p] = True
                        stack.append(p)
        # Hidden singles: a value with exactly one home in a unit goes there.
        progressed = False
        for unit in units:
            counts = [0] * n
            last = [-1] * n
            for cell in unit:
                m = domains[cell]
                while m:
                    lsb = m & -m
                    v = lsb.bit_length() - 1
                    counts[v] += 1
                    last[v] = cell
                    m ^= lsb
            for v in range(n):
                cnt = counts[v]
                if cnt == 0:
                    return False
                if cnt == 1:
                    cell = last[v]
                    if domains[cell] != (1 << v):
                        domains[cell] = 1 << v
                        if not in_stack[cell]:
                            in_stack[cell] = True
                            stack.append(cell)
                        progressed = True
        if not progressed:
            return True


def _solve_cells(n, grid, succ, pred, lo, hi):
    peers, units = _structures(n)
    full = (1 << n) - 1
    domains = []
    for a in range(n * n):
        g = grid[a]
        if g:
            domains.append(1 << (g - 1))
        else:
            domains.append(full & (((1 << (hi[a] + 1)) - 1) ^ ((1 << lo[a]) - 1)))
    if not _propagate(domains, list(range(n * n)), n, peers, units, succ, pred):
        return None

    def search(dom):
        # Branch on the unresolved cell with the fewest candidates (MRV).
        best = -1
        best_count = n + 1
        for a in range(n * n):
            cnt = dom[a].bit_count()
            if 1 < cnt < best_count:
                best_count = cnt
                best = a
                if cnt == 2:
                    break
        if best < 0:
            return dom
        m = dom[best]
        while m:
            lsb = m & -m
            m ^= lsb
            child = dom[:]
            child[best] = lsb
            if _propagate(child, [best], n, peers, units, succ, pred):
                solved = search(child)
                if solved is not None:
                    return solved
        return None

    solved = search(domains)
    if solved is None:
        return None
    return [[solved[r * n + c].bit_length() for c in range(n)] for r in range(n)]


# ---------------------------------------------------------------------------
# Row-permutation solver
# ---------------------------------------------------------------------------

def _solve_rows(n, grid, ineqs, lo, hi):
    horiz = [[] for _ in range(n)]   # per row: (c1, c2) with val[c1] < val[c2]
    vert = [[] for _ in range(n)]    # per row: (c, r2, c2, is_less)
    for r1, c1, r2, c2 in ineqs:
        if r1 == r2:
            horiz[r1].append((c1, c2))
        else:
            vert[r1].append((c1, r2, c2, True))
            vert[r2].append((c2, r1, c1, False))

    candidates = []
    for r in range(n):
        base = grid[r * n:(r + 1) * n]
        row = [g - 1 if g else -1 for g in base]
        empty = [c for c in range(n) if row[c] < 0]
        used = {v for v in row if v >= 0}
        missing = [v for v in range(n) if v not in used]
        bound_masks = [
            ((1 << (hi[r * n + c] + 1)) - 1) ^ ((1 << lo[r * n + c]) - 1)
            for c in range(n)
        ]
        cands = []
        for perm in permutations(missing):
            for c, v in zip(empty, perm):
                row[c] = v
            ok = True
            for c in range(n):
                if not (bound_masks[c] >> row[c]) & 1:
                    ok = False
                    break
            if ok:
                for c1, c2 in horiz[r]:
                    if row[c1] >= row[c2]:
                        ok = False
                        break
            if ok:
                packed = 0
                for c in range(n):
                    packed |= 1 << (c * n + row[c])
                cands.append((packed, tuple(row)))
        if not cands:
            return None
        candidates.append(cands)

    full = (1 << n) - 1
    assigned = [None] * n

    def feasible(r, vals, col_packed):
        for c, r2, c2, is_less in vert[r]:
            other = assigned[r2]
            v = vals[c]
            if other is not None:
                if is_less:
                    if v >= other[c2]:
                        return False
                elif v <= other[c2]:
                    return False
            else:
                # Forward check: some value still free in column c2
                # (excluding the one this row itself places there) must
                # be able to satisfy the inequality.
                avail = full & ~((col_packed >> (c2 * n)) & full)
                avail &= ~(1 << vals[c2])
                if is_less:
                    if not (avail >> (v + 1)):
                        return False
                elif not (avail & ((1 << v) - 1)):
                    return False
        return True

    def dfs(placed, col_packed):
        if placed == n:
            return True
        # Dynamic MRV: place the unassigned row with the fewest feasible
        # candidates next. A static row order thrashes badly on Latin
        # completion (measured >1.8 s/puzzle at N=8 with 16 givens,
        # versus milliseconds with MRV row choice). The scan for a row
        # stops as soon as it can no longer beat the current best.
        best_r = -1
        best = None
        for r in range(n):
            if assigned[r] is not None:
                continue
            limit = len(best) if best is not None else None
            feas = []
            for packed, vals in candidates[r]:
                if packed & col_packed:
                    continue
                if feasible(r, vals, col_packed):
                    feas.append((packed, vals))
                    if limit is not None and len(feas) >= limit:
                        break
            else:
                # Scan completed, so feas is this row's exact count.
                if best is None or len(feas) < len(best):
                    best_r, best = r, feas
                    if len(best) <= 1:
                        break
        if not best:
            return False
        for packed, vals in best:
            assigned[best_r] = vals
            if dfs(placed + 1, col_packed | packed):
                return True
            assigned[best_r] = None
        return False

    if not dfs(0, 0):
        return None
    return [[v + 1 for v in assigned[r]] for r in range(n)]


# ---------------------------------------------------------------------------
# Dispatch + I/O
# ---------------------------------------------------------------------------

def solve_one(n, grid, ineqs, force=None):
    """Solve one puzzle. grid is a flat list of n*n ints (0 = empty)."""
    succ = [[] for _ in range(n * n)]
    pred = [[] for _ in range(n * n)]
    for r1, c1, r2, c2 in ineqs:
        a = r1 * n + c1
        b = r2 * n + c2
        succ[a].append(b)
        pred[b].append(a)
    lo, hi = _chain_bounds(n, succ, pred)

    if force == "cells":
        return _solve_cells(n, grid, succ, pred, lo, hi)
    if force == "rows":
        return _solve_rows(n, grid, ineqs, lo, hi)

    # Bench-driven dispatch (N=8, K=16, 32 puzzles per density):
    # row-permutation search loses to cell MRV at every density up to
    # 5 givens/row (work=960: 192 ms vs 19 ms; work=192: 25 vs 9;
    # work=48: 9.4 vs 7.6) and only edges ahead once the givens are
    # very dense (work=16: 5.7 vs 6.6 ms; work=8: 4.6 vs 6.1 ms).
    # Row search is therefore used only when candidate generation is
    # trivially cheap (work <= 16); everything else goes to cells.
    work = 0
    for r in range(n):
        givens = sum(1 for c in range(n) if grid[r * n + c])
        work += _FACTORIAL[n - givens]
    if work <= 16:
        solved = _solve_rows(n, grid, ineqs, lo, hi)
        if solved is not None:
            return solved
    return _solve_cells(n, grid, succ, pred, lo, hi)


def solve_text(text):
    data = list(map(int, text.split()))
    if not data:
        return ""
    pos = 0
    t = data[pos]
    pos += 1
    out_lines = []
    for _ in range(t):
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
            out_lines.append(" ".join(map(str, row)))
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
            with open(os.path.join(in_dir, name), "r", encoding="utf-8") as fh:
                result = solve_text(fh.read())
            out_path = os.path.join(out_dir, name[:-3] + ".out")
            with open(out_path, "w", encoding="utf-8") as fh:
                fh.write(result)
        return
    sys.stdout.write(solve_text(sys.stdin.read()))


if __name__ == "__main__":
    main()
