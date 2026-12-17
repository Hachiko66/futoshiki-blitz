"""Futoshiki Blitz solver.

Bitmask domains with queue-driven propagation (singleton peer removal +
inequality bound pushes), hidden-single and naked-pair deduction on
dirty rows/columns, static inequality-chain bounds, and MRV branching
with degree tie-break. If a puzzle's search exceeds a small node
budget, it restarts from root singleton-consistency probing (every
candidate value tried under propagation, contradictions eliminated),
which collapses the hardest minimal-clue grids. Reads the single file
in /input and writes /output/<id>.out; falls back to stdin -> stdout
when /input is absent (local testing).
"""
import os
import sys

_STRUCT = {}
POP = [bin(i).count('1') for i in range(256)]


class _Budget(Exception):
    pass


def structure(n):
    """Peers, units (rows + columns) and per-cell unit ids, cached."""
    st = _STRUCT.get(n)
    if st is None:
        nn = n * n
        peers = []
        cell_units = []
        for i in range(nn):
            r, c = divmod(i, n)
            ps = [r * n + cc for cc in range(n) if cc != c]
            ps += [rr * n + c for rr in range(n) if rr != r]
            peers.append(tuple(ps))
            cell_units.append((r, n + c))
        units = []
        for r in range(n):
            units.append(tuple(r * n + c for c in range(n)))
        for c in range(n):
            units.append(tuple(r * n + c for r in range(n)))
        st = (tuple(peers), tuple(units), tuple(cell_units))
        _STRUCT[n] = st
    return st


def solve(n, grid, ineqs):
    """grid: list of n*n ints (0 = empty). ineqs: list of (a, b), a < b.
    Returns the solved domain list (all singletons)."""
    nn = n * n
    full = (1 << n) - 1
    peers, units, cell_units = structure(n)
    succ = [[] for _ in range(nn)]
    pred = [[] for _ in range(nn)]
    for a, b in ineqs:
        succ[a].append(b)
        pred[b].append(a)
    degree = [len(succ[i]) + len(pred[i]) for i in range(nn)]

    # Static bounds from inequality chains: a cell at the end of a chain
    # of length L cannot be below L+1, and dually from above.
    lo = [1] * nn
    hi = [n] * nn
    for _ in range(n):
        changed = False
        for a, b in ineqs:
            if lo[b] <= lo[a]:
                lo[b] = lo[a] + 1
                changed = True
            if hi[a] >= hi[b]:
                hi[a] = hi[b] - 1
                changed = True
        if not changed:
            break

    dom = [(((1 << (hi[i] - lo[i] + 1)) - 1) << (lo[i] - 1)) if lo[i] <= hi[i]
           else 0 for i in range(nn)]
    # Only givens and chain-tightened cells can push anything at first.
    init_stack = []
    for i, v in enumerate(grid):
        if v:
            dom[i] = 1 << (v - 1)
            init_stack.append(i)
        elif lo[i] > 1 or hi[i] < n:
            init_stack.append(i)

    # Reused flag buffers (propagate calls never nest).
    inq = bytearray(nn)
    dirty_flag = bytearray(2 * n)
    zeros_nn = bytes(nn)
    zeros_2n = bytes(2 * n)
    pop = POP

    def propagate(dom, stack, dirty_all=False):
        """Drain the work stack, then apply hidden singles and naked
        pairs on dirty units until a fixed point. False = contradiction."""
        inq[:] = zeros_nn
        dirty_flag[:] = zeros_2n
        dirty = []
        for i in stack:
            inq[i] = 1
        if dirty_all:
            dirty = list(range(2 * n))
            for u in dirty:
                dirty_flag[u] = 1
        else:
            for i in stack:
                u1, u2 = cell_units[i]
                if not dirty_flag[u1]:
                    dirty_flag[u1] = 1
                    dirty.append(u1)
                if not dirty_flag[u2]:
                    dirty_flag[u2] = 1
                    dirty.append(u2)
        stack_append = stack.append
        dirty_append = dirty.append
        while True:
            while stack:
                i = stack.pop()
                inq[i] = 0
                m = dom[i]
                if m == 0:
                    return False
                u1, u2 = cell_units[i]
                if not dirty_flag[u1]:
                    dirty_flag[u1] = 1
                    dirty_append(u1)
                if not dirty_flag[u2]:
                    dirty_flag[u2] = 1
                    dirty_append(u2)
                if m & (m - 1) == 0:
                    for p in peers[i]:
                        if dom[p] & m:
                            dom[p] &= ~m
                            if dom[p] == 0:
                                return False
                            if not inq[p]:
                                inq[p] = 1
                                stack_append(p)
                si = succ[i]
                if si:
                    # i < j  =>  j > min(i)
                    keep = ~((1 << (m & -m).bit_length()) - 1)
                    for j in si:
                        if dom[j] & ~keep:
                            dom[j] &= keep
                            if dom[j] == 0:
                                return False
                            if not inq[j]:
                                inq[j] = 1
                                stack_append(j)
                pi = pred[i]
                if pi:
                    # j < i  =>  j < max(i)
                    keep = (1 << (m.bit_length() - 1)) - 1
                    for j in pi:
                        if dom[j] & ~keep:
                            dom[j] &= keep
                            if dom[j] == 0:
                                return False
                            if not inq[j]:
                                inq[j] = 1
                                stack_append(j)
            # Hidden singles: a value that fits in only one cell of a
            # row/column must go there. Bit trick over the unit's masks:
            # `once` = values seen, `twice` = values seen at least twice.
            # Naked pairs: two cells sharing the same two candidates
            # push those values out of the rest of the unit.
            assigned = False
            while dirty:
                u = dirty.pop()
                dirty_flag[u] = 0
                unit = units[u]
                once = 0
                twice = 0
                pair_cells = []
                for i in unit:
                    m = dom[i]
                    twice |= once & m
                    once |= m
                    if pop[m] == 2:
                        pair_cells.append(i)
                if once != full:
                    return False
                singles = once & ~twice
                while singles:
                    bit = singles & -singles
                    singles ^= bit
                    for i in unit:
                        if dom[i] & bit:
                            if dom[i] != bit:
                                dom[i] = bit
                                if not inq[i]:
                                    inq[i] = 1
                                    stack_append(i)
                                assigned = True
                            break
                    else:
                        return False
                for x in range(len(pair_cells)):
                    i = pair_cells[x]
                    mi = dom[i]
                    if pop[mi] != 2:
                        continue
                    for y in range(x + 1, len(pair_cells)):
                        j = pair_cells[y]
                        if dom[j] == mi:
                            for k in unit:
                                if k != i and k != j and dom[k] & mi:
                                    dom[k] &= ~mi
                                    if dom[k] == 0:
                                        return False
                                    if not inq[k]:
                                        inq[k] = 1
                                        stack_append(k)
                                    assigned = True
            if not assigned:
                return True

    node_count = [0]
    budget_on = [True]

    def search(dom):
        node_count[0] += 1
        if budget_on[0] and node_count[0] > 50:
            raise _Budget()
        best = -1
        best_cnt = n + 1
        best_deg = -1
        for i, m in enumerate(dom):
            cnt = pop[m]
            if 1 < cnt and (cnt < best_cnt or
                            (cnt == best_cnt and degree[i] > best_deg)):
                best_cnt = cnt
                best_deg = degree[i]
                best = i
        if best < 0:
            return dom
        m = dom[best]
        while m:
            bit = m & -m
            m ^= bit
            nd = dom[:]
            nd[best] = bit
            if propagate(nd, [best]):
                got = search(nd)
                if got is not None:
                    return got
        return None

    def probe_root(dom):
        """Singleton consistency at the root: try every candidate of
        every open cell under propagation and eliminate the values
        that contradict, to a fixed point."""
        changed = True
        while changed:
            changed = False
            for i in range(nn):
                m = dom[i]
                if pop[m] <= 1:
                    continue
                bad = 0
                mm = m
                while mm:
                    bit = mm & -mm
                    mm ^= bit
                    nd = dom[:]
                    nd[i] = bit
                    if not propagate(nd, [i]):
                        bad |= bit
                if bad == m:
                    return False
                if bad:
                    dom[i] = m & ~bad
                    if not propagate(dom, [i]):
                        return False
                    changed = True
        return True

    if not propagate(dom, init_stack, dirty_all=True):
        return None
    root_dom = dom[:]
    try:
        return search(dom)
    except _Budget:
        # Hard grid: restart from the root domains strengthened by
        # probing, then search without a budget.
        dom = root_dom
        if not probe_root(dom):
            return None
        budget_on[0] = False
        node_count[0] = 0
        return search(dom)


_ROW_CACHE = {}


def row_text(values):
    key = bytes(values)
    text = _ROW_CACHE.get(key)
    if text is None:
        text = ' '.join(map(str, values))
        _ROW_CACHE[key] = text
    return text


def main():
    if os.path.isdir('/input'):
        names = os.listdir('/input')
        name = names[0]
        with open('/input/' + name, 'rb') as f:
            data = f.read()
    else:
        name = None
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    pos = 0
    t = nums[pos]
    pos += 1
    out = []
    for _ in range(t):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        grid = nums[pos:pos + n * n]
        pos += n * n
        ineqs = []
        for _ in range(k):
            r1, c1, r2, c2 = nums[pos:pos + 4]
            pos += 4
            ineqs.append((r1 * n + c1, r2 * n + c2))
        sol = solve(n, grid, ineqs)
        for r in range(n):
            base = r * n
            out.append(row_text([sol[base + c].bit_length()
                                 for c in range(n)]))
    text = '\n'.join(out) + '\n'
    if name is not None:
        os.makedirs('/output', exist_ok=True)
        with open('/output/' + name[:-3] + '.out', 'w') as f:
            f.write(text)
    else:
        sys.stdout.write(text)


if __name__ == '__main__':
    main()
