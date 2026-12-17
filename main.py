"""Fast Futoshiki solver (make.fun entry).

Contract
--------
* Input directory:  $MAKEFUN_INPUT_DIR, else ``/input``.
* Output directory: $MAKEFUN_OUTPUT_DIR, else ``/output``.
* The input directory holds one file ``<id>.in``; the answer is written
  to ``<id>.out`` in the output directory.
* Input format: ``T`` then, per puzzle, ``N K``, the N x N grid
  (0 = empty, otherwise a given), and K lines ``r1 c1 r2 c2`` meaning
  cell(r1, c1) < cell(r2, c2).  Each puzzle has a unique solution.
* Output format: per puzzle, N lines of space-separated values.

Method
------
Every cell carries a bitmask domain (bit v set <=> value v is still
possible).  Domains are seeded from the givens and from static bounds
derived from the longest inequality chains through each cell, then
pruned to a fixpoint by row/column singleton elimination, inequality
bound propagation and hidden singles.  Search branches on the
minimum-remaining-values cell (ties broken by inequality degree), so
even sparsely-given 8x8 puzzles collapse after very little guessing.
"""

import os
import sys

sys.setrecursionlimit(10000)

# ---------------------------------------------------------------------------
# Per-size geometry, built once and shared by every puzzle of that size.
# ---------------------------------------------------------------------------

_GEOMETRY = {}


def geometry(n):
    """Return (row_of, col_of, units, below_mask, above_mask) for size n.

    ``units`` is the list of rows followed by the list of columns, each a
    list of flat cell indices.  ``below_mask[v]`` has bits 1..v-1 set and
    ``above_mask[v]`` has bits v+1..n set.
    """
    cached = _GEOMETRY.get(n)
    if cached is not None:
        return cached
    row_of = [idx // n for idx in range(n * n)]
    col_of = [idx % n for idx in range(n * n)]
    units = [[row * n + col for col in range(n)] for row in range(n)]
    units += [[row * n + col for row in range(n)] for col in range(n)]
    below_mask = [(1 << value) - 2 if value > 1 else 0 for value in range(n + 2)]
    full = (1 << (n + 1)) - 2
    above_mask = [full & ~((1 << (value + 1)) - 1) for value in range(n + 2)]
    cached = (row_of, col_of, units, below_mask, above_mask)
    _GEOMETRY[n] = cached
    return cached


def chain_bounds(n, pairs):
    """Static (low, high) value bound per cell from inequality chains.

    If the longest chain of cells that must sit below a cell has length
    L, the cell is at least L + 1; symmetrically a chain of length U
    above it caps it at n - U.  Computed with a topological sweep of
    the inequality DAG (Kahn's algorithm); a cyclic constraint set --
    impossible in a valid puzzle -- simply yields the loosest bounds
    and is then refuted by bound propagation during search.
    """
    total = n * n
    successors = [[] for _ in range(total)]
    indegree = [0] * total
    for small, big in pairs:
        successors[small].append(big)
        indegree[big] += 1

    order = [cell for cell in range(total) if indegree[cell] == 0]
    head = 0
    while head < len(order):
        cell = order[head]
        head += 1
        for nxt in successors[cell]:
            indegree[nxt] -= 1
            if indegree[nxt] == 0:
                order.append(nxt)
    if len(order) != total:  # cycle: no useful static bounds
        return [1] * total, [n] * total

    longest_below = [0] * total
    for cell in order:
        step = longest_below[cell] + 1
        for nxt in successors[cell]:
            if step > longest_below[nxt]:
                longest_below[nxt] = step
    longest_above = [0] * total
    for cell in reversed(order):
        best = 0
        for nxt in successors[cell]:
            cand = longest_above[nxt] + 1
            if cand > best:
                best = cand
        longest_above[cell] = best

    low = [length + 1 for length in longest_below]
    high = [n - length for length in longest_above]
    return low, high


class Solver:
    """Bitmask-domain Futoshiki solver for one puzzle."""

    __slots__ = (
        "n", "total", "pairs", "degree",
        "row_of", "col_of", "units", "below_mask", "above_mask",
    )

    def __init__(self, n, pairs):
        self.n = n
        self.total = n * n
        self.pairs = pairs
        degree = [0] * self.total
        for small, big in pairs:
            degree[small] += 1
            degree[big] += 1
        self.degree = degree
        (self.row_of, self.col_of, self.units,
         self.below_mask, self.above_mask) = geometry(n)

    def initial_domains(self, grid):
        """Seed domains from chain bounds intersected with the givens."""
        n = self.n
        low, high = chain_bounds(n, self.pairs)
        domains = []
        for idx in range(self.total):
            mask = 0
            for value in range(low[idx], high[idx] + 1):
                mask |= 1 << value
            given = grid[idx]
            if given:
                mask &= 1 << given
            domains.append(mask)
        return domains

    def _prune_bounds_and_singletons(self, doms):
        """Singleton elimination + inequality bounds to a fixpoint."""
        n = self.n
        row_of = self.row_of
        col_of = self.col_of
        below_mask = self.below_mask
        above_mask = self.above_mask
        while True:
            changed = False
            # Values already placed in each row / column.
            row_used = [0] * n
            col_used = [0] * n
            for idx, mask in enumerate(doms):
                if mask == 0:
                    return False
                if mask & (mask - 1) == 0:  # singleton
                    row = row_of[idx]
                    col = col_of[idx]
                    if row_used[row] & mask or col_used[col] & mask:
                        return False  # duplicate placed value
                    row_used[row] |= mask
                    col_used[col] |= mask
            for idx, mask in enumerate(doms):
                if mask & (mask - 1):
                    pruned = mask & ~row_used[row_of[idx]] & ~col_used[col_of[idx]]
                    if pruned == 0:
                        return False
                    if pruned != mask:
                        doms[idx] = pruned
                        changed = True
            # a < b: a keeps only values below max(b), b only values
            # above min(a).  Iterating this walks bounds along chains
            # through still-empty cells.
            for small, big in self.pairs:
                small_mask = doms[small]
                big_mask = doms[big]
                pruned_small = small_mask & below_mask[big_mask.bit_length() - 1]
                if pruned_small == 0:
                    return False
                if pruned_small != small_mask:
                    doms[small] = pruned_small
                    changed = True
                    small_mask = pruned_small
                lowest_small = (small_mask & -small_mask).bit_length() - 1
                pruned_big = big_mask & above_mask[lowest_small]
                if pruned_big == 0:
                    return False
                if pruned_big != big_mask:
                    doms[big] = pruned_big
                    changed = True
            if not changed:
                return True

    def _prune_hidden_singles(self, doms):
        """Force any value that fits in only one cell of a row/column.

        Returns True if some domain changed, False if nothing changed,
        and None if a value fits nowhere (contradiction).
        """
        changed = False
        for unit in self.units:
            for value in range(1, self.n + 1):
                bit = 1 << value
                spot = -1
                for idx in unit:
                    if doms[idx] & bit:
                        if spot >= 0:
                            spot = -2
                            break
                        spot = idx
                if spot == -1:
                    return None
                if spot >= 0 and doms[spot] != bit:
                    doms[spot] = bit
                    changed = True
        return changed

    def propagate(self, doms):
        """Prune ``doms`` in place to a full fixpoint; False = dead end."""
        while True:
            if not self._prune_bounds_and_singletons(doms):
                return False
            hidden = self._prune_hidden_singles(doms)
            if hidden is None:
                return False
            if not hidden:
                return True

    def search(self, doms):
        """Depth-first MRV search; returns the solved grid or None."""
        if not self.propagate(doms):
            return None
        pick = -1
        pick_size = self.n + 1
        pick_degree = -1
        for idx, mask in enumerate(doms):
            size = mask.bit_count()
            if size > 1 and (
                size < pick_size
                or (size == pick_size and self.degree[idx] > pick_degree)
            ):
                pick = idx
                pick_size = size
                pick_degree = self.degree[idx]
        if pick < 0:  # every domain is a singleton: solved
            return [(mask & -mask).bit_length() - 1 for mask in doms]
        remaining = doms[pick]
        while remaining:
            bit = remaining & -remaining
            remaining ^= bit
            trial = doms[:]
            trial[pick] = bit
            solved = self.search(trial)
            if solved is not None:
                return solved
        return None

    def solve(self, grid):
        return self.search(self.initial_domains(grid))


def solve_puzzle(n, grid, raw_pairs):
    """Solve one puzzle, tolerating 0-based or 1-based coordinates.

    A 0 coordinate proves 0-based indexing and a coordinate equal to n
    proves 1-based.  When every coordinate lies in 1..n-1 the base is
    ambiguous: 0-based (the usual programming convention) is tried
    first, with 1-based as a fallback if that reading is unsatisfiable.
    """
    coords = [coord for pair in raw_pairs for coord in pair]
    if coords and min(coords) == 0:
        bases = (0,)
    elif coords and max(coords) == n:
        bases = (1,)
    else:
        bases = (0, 1)
    for base in bases:
        pairs = []
        for r1, c1, r2, c2 in raw_pairs:
            r1 -= base
            c1 -= base
            r2 -= base
            c2 -= base
            if not (0 <= r1 < n and 0 <= c1 < n and 0 <= r2 < n and 0 <= c2 < n):
                pairs = None
                break
            pairs.append((r1 * n + c1, r2 * n + c2))
        if pairs is None:
            continue
        solved = Solver(n, pairs).solve(grid)
        if solved is not None:
            return solved
    raise ValueError("puzzle has no solution")


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"

    names = sorted(
        name for name in os.listdir(in_dir)
        if os.path.isfile(os.path.join(in_dir, name))
    )
    if not names:
        raise FileNotFoundError("no input file in %r" % in_dir)
    in_name = next((name for name in names if name.endswith(".in")), names[0])
    stem = in_name[:-3] if in_name.endswith(".in") else os.path.splitext(in_name)[0]

    with open(os.path.join(in_dir, in_name), "rb") as handle:
        numbers = list(map(int, handle.read().split()))

    pos = 0
    puzzle_count = numbers[pos] if numbers else 0
    pos += 1
    out_lines = []
    for _ in range(puzzle_count):
        n = numbers[pos]
        k = numbers[pos + 1]
        pos += 2
        grid = numbers[pos:pos + n * n]
        if len(grid) != n * n or pos + n * n + 4 * k > len(numbers):
            raise ValueError("truncated puzzle input")
        pos += n * n
        raw_pairs = [tuple(numbers[pos + 4 * i:pos + 4 * i + 4]) for i in range(k)]
        pos += 4 * k
        solved = solve_puzzle(n, grid, raw_pairs)
        for row in range(n):
            out_lines.append(" ".join(map(str, solved[row * n:(row + 1) * n])))

    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, stem + ".out"), "w") as handle:
        if out_lines:
            handle.write("\n".join(out_lines) + "\n")


if __name__ == "__main__":
    main()
