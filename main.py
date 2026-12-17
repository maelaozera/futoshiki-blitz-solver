"""Fast Futoshiki batch solver.

Each cell keeps its candidate values as a bitmask (bit v-1 set means the
value v is still possible).  A work queue propagates every shrinkage:

* a cell reduced to one value removes that value from its row and column;
* an inequality a < b trims b to values above the smallest value a can
  still take, and trims a to values below the largest value b can still
  take, so bounds travel through empty cells along inequality chains;
* when the queue drains, hidden singles are looked for in every row and
  column (a value that fits in only one cell of the unit is placed).

Search branches on the cell with the fewest candidates left (MRV),
trying its values smallest first, on a copy of the mask list.
"""

import os
import sys

# Per-size tables, built once and shared by every puzzle of that size:
# peers (row+column neighbours), units (rows then columns), the full
# mask, and the below/above bound masks used for inequalities.
_TABLES = {}

# Candidate counts for every mask up to 12 values; larger grids (not in
# this bounty, where N is 4 to 8) fall back to int.bit_count().
_POPCOUNT = tuple(mask.bit_count() for mask in range(1 << 12))


def tables(n):
    tab = _TABLES.get(n)
    if tab is not None:
        return tab
    peers = []
    for r in range(n):
        for c in range(n):
            cell_peers = [r * n + cc for cc in range(n) if cc != c]
            cell_peers += [rr * n + c for rr in range(n) if rr != r]
            peers.append(tuple(cell_peers))
    units = [tuple(r * n + c for c in range(n)) for r in range(n)]
    units += [tuple(r * n + c for r in range(n)) for c in range(n)]
    # The two unit indices (its row, then its column) each cell sits in.
    cell_units = tuple((r, n + c) for r in range(n) for c in range(n))
    full = (1 << n) - 1
    # below[v]: values strictly under v; above[v]: values strictly over v.
    below = [0] * (n + 2)
    above = [0] * (n + 2)
    for v in range(1, n + 1):
        below[v] = (1 << (v - 1)) - 1
        above[v] = full ^ ((1 << v) - 1)
    tab = (tuple(peers), tuple(units), full, below, above, cell_units)
    _TABLES[n] = tab
    return tab


def propagate(dom, queue, tab, ineq):
    """Shrink domains in place to a fixed point; False on contradiction."""
    peers, units, full, below, above, cell_units = tab
    # A cell already waiting in the queue need not be queued again: when
    # it is reached it will be processed with its latest, smallest mask.
    # Likewise only units containing a shrunken cell can gain a hidden
    # single, so only those units are rescanned below.
    queued = bytearray(len(dom))
    dirty = bytearray(len(units))
    dirty_units = []
    for i in queue:
        queued[i] = 1
        for u in cell_units[i]:
            if not dirty[u]:
                dirty[u] = 1
                dirty_units.append(u)
    while True:
        while queue:
            i = queue.pop()
            queued[i] = 0
            mask = dom[i]
            if mask & (mask - 1) == 0:
                # Singleton: its value leaves the row and the column.
                keep = ~mask
                for p in peers[i]:
                    old = dom[p]
                    if old & mask:
                        new = old & keep
                        if new == 0:
                            return False
                        dom[p] = new
                        if not queued[p]:
                            queued[p] = 1
                            queue.append(p)
                        for u in cell_units[p]:
                            if not dirty[u]:
                                dirty[u] = 1
                                dirty_units.append(u)
            neighbours = ineq[i]
            if neighbours:
                # i < other: other must exceed i's smallest value.
                # i > other: other must stay under i's largest value.
                over_min = above[(mask & -mask).bit_length()]
                under_max = below[mask.bit_length()]
                for other, is_smaller in neighbours:
                    allowed = over_min if is_smaller else under_max
                    old = dom[other]
                    new = old & allowed
                    if new != old:
                        if new == 0:
                            return False
                        dom[other] = new
                        if not queued[other]:
                            queued[other] = 1
                            queue.append(other)
                        for u in cell_units[other]:
                            if not dirty[u]:
                                dirty[u] = 1
                                dirty_units.append(u)
        # Hidden singles: in each unit, values occurring in exactly one
        # cell are forced into that cell.  seen/twice track, per value,
        # whether it has occurred once or at least twice in the unit.
        forced = []
        scan = [units[u] for u in dirty_units]
        for u in dirty_units:
            dirty[u] = 0
        dirty_units.clear()
        for unit in scan:
            seen = 0
            twice = 0
            for i in unit:
                m = dom[i]
                twice |= seen & m
                seen |= m
            if seen != full:
                return False
            hidden = seen & ~twice
            if hidden:
                for i in unit:
                    h = dom[i] & hidden
                    if h and dom[i] != h:
                        if h & (h - 1):
                            return False
                        forced.append((i, h))
        if not forced:
            return True
        for i, h in forced:
            if dom[i] & h == 0:
                return False
            if dom[i] != h:
                dom[i] = h
                if not queued[i]:
                    queued[i] = 1
                    queue.append(i)
                for u in cell_units[i]:
                    if not dirty[u]:
                        dirty[u] = 1
                        dirty_units.append(u)


def search(dom, tab, ineq):
    """Branch on the most constrained cell; dom is already propagated."""
    best = -1
    best_size = 100
    popcount = _POPCOUNT
    for i, mask in enumerate(dom):
        size = popcount[mask] if mask < 4096 else mask.bit_count()
        if 1 < size < best_size:
            best = i
            best_size = size
            if size == 2:
                break
    if best < 0:
        return dom
    mask = dom[best]
    while mask:
        bit = mask & -mask
        mask ^= bit
        child = dom.copy()
        child[best] = bit
        if propagate(child, [best], tab, ineq):
            solved = search(child, tab, ineq)
            if solved is not None:
                return solved
    return None


def solve_puzzle(nums, pos):
    """Solve one puzzle from the flat number list; return (n, dom, pos)."""
    n = nums[pos]
    k = nums[pos + 1]
    pos += 2
    tab = tables(n)
    full = tab[2]
    dom = [full] * (n * n)
    ineq = [[] for _ in range(n * n)]
    queue = []
    queued = bytearray(n * n)
    for i in range(n * n):
        given = nums[pos + i]
        if given:
            dom[i] = 1 << (given - 1)
            queue.append(i)
            queued[i] = 1
    pos += n * n
    for _ in range(k):
        a = nums[pos] * n + nums[pos + 1]
        b = nums[pos + 2] * n + nums[pos + 3]
        pos += 4
        # a < b: from a's side it is the smaller cell, from b's the larger.
        ineq[a].append((b, True))
        ineq[b].append((a, False))
        if not queued[a]:
            queue.append(a)
            queued[a] = 1
        if not queued[b]:
            queue.append(b)
            queued[b] = 1
    if not propagate(dom, queue, tab, ineq):
        raise ValueError("puzzle has no solution")
    solved = search(dom, tab, ineq)
    if solved is None:
        raise ValueError("puzzle has no solution")
    return n, solved, pos


def solve_batch(data):
    """Solve a whole input file's bytes and return the output bytes."""
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    pos = 1
    lines = []
    for _ in range(nums[0]):
        n, dom, pos = solve_puzzle(nums, pos)
        for r in range(n):
            row = dom[r * n:(r + 1) * n]
            lines.append(" ".join(str(mask.bit_length()) for mask in row))
    return ("\n".join(lines) + "\n").encode()


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    names = []
    if os.path.isdir(in_dir):
        names = [name for name in os.listdir(in_dir) if name.endswith(".in")]
    if names:
        name = sorted(names)[0]
        with open(os.path.join(in_dir, name), "rb") as handle:
            data = handle.read()
        out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
        os.makedirs(out_dir, exist_ok=True)
        out_path = os.path.join(out_dir, name[:-3] + ".out")
        with open(out_path, "wb") as handle:
            handle.write(solve_batch(data))
    else:
        sys.stdout.buffer.write(solve_batch(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
