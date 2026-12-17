"""Futoshiki fastest solver.

Bitmask domains + inequality chain bounds + arc consistency +
singleton cascade + hidden singles + MRV search.
Stdlib only (os/sys).
"""
import os
import sys

# Per-N cache: (peers, units, full_mask)
_CTX = {}


def ctx_for(n):
    ctx = _CTX.get(n)
    if ctx is not None:
        return ctx
    m = n * n
    peers = []
    for r in range(n):
        base = r * n
        for c in range(n):
            ps = [base + j for j in range(n) if j != c]
            ps += [i * n + c for i in range(n) if i != r]
            peers.append(ps)
    units = []
    for r in range(n):
        units.append(list(range(r * n, r * n + n)))
    for c in range(n):
        units.append([i * n + c for i in range(n)])
    ctx = (peers, units, (1 << n) - 1)
    _CTX[n] = ctx
    return ctx


def propagate(dom, peers, units, full, out_e, in_e, stack):
    """Propagate to fixpoint in place. Return False on contradiction.

    stack: cells whose domain just changed.
    """
    inq = bytearray(len(dom))
    for c in stack:
        inq[c] = 1
    while True:
        while stack:
            c = stack.pop()
            inq[c] = 0
            d = dom[c]
            if d == 0:
                return False
            if d & (d - 1) == 0:  # singleton: eliminate from peers
                nd_bit = ~d
                for p in peers[c]:
                    pd = dom[p]
                    if pd & d:
                        if pd == d:
                            return False
                        dom[p] = pd & nd_bit
                        if not inq[p]:
                            inq[p] = 1
                            stack.append(p)
            # Arc consistency on inequality edges incident to c.
            # c < b  =>  b > min(c)
            low = d & -d
            greater = full & ~((low << 1) - 1)
            for b in out_e[c]:
                bd = dom[b]
                nb = bd & greater
                if nb != bd:
                    if nb == 0:
                        return False
                    dom[b] = nb
                    if not inq[b]:
                        inq[b] = 1
                        stack.append(b)
            # a < c  =>  a < max(c)
            smaller = (1 << (d.bit_length() - 1)) - 1
            for a in in_e[c]:
                ad = dom[a]
                na = ad & smaller
                if na != ad:
                    if na == 0:
                        return False
                    dom[a] = na
                    if not inq[a]:
                        inq[a] = 1
                        stack.append(a)
        # Hidden singles in every row/column, via once/twice bit tricks.
        for unit in units:
            once = 0
            twice = 0
            for c in unit:
                d = dom[c]
                twice |= once & d
                once |= d
            if once != full:
                return False  # some value has no home in this unit
            hs = once & ~twice
            while hs:
                bit = hs & -hs
                hs ^= bit
                for c in unit:
                    if dom[c] & bit:
                        if dom[c] != bit:
                            dom[c] = bit
                            if not inq[c]:
                                inq[c] = 1
                                stack.append(c)
                        break
                else:
                    return False
        if stack:
            continue
        # Second tier, only at a hidden-single fixpoint: naked pairs.
        # Two cells in a unit sharing the same 2-candidate domain lock
        # those values out of the rest of the unit.
        if all(d & (d - 1) == 0 for d in dom):
            return True
        for unit in units:
            twos = []
            for c in unit:
                d = dom[c]
                x = d & (d - 1)
                if x and x & (x - 1) == 0:  # exactly two candidates
                    twos.append(d)
            for i in range(len(twos)):
                mask = twos[i]
                if twos.count(mask) > 2:
                    return False
                if twos.count(mask) == 2 and mask not in twos[:i]:
                    keep = ~mask
                    for c in unit:
                        d = dom[c]
                        if d != mask and d & mask:
                            nd = d & keep
                            if nd == 0:
                                return False
                            dom[c] = nd
                            if not inq[c]:
                                inq[c] = 1
                                stack.append(c)
        if not stack:
            return True


class _Budget(Exception):
    pass


def search(dom, peers, units, full, out_e, in_e, net, nbr_w, budget):
    """Branch-and-propagate. Two modes:

    nbr_w is None (cheap mode): plain MRV, ties by static inequality
    degree -- fastest per node, and most puzzles need only a handful of
    nodes. If the node budget runs out, raise _Budget and the caller
    restarts in strong mode.

    Strong mode: branch on min candidates / weighted dynamic degree,
    where an unsolved inequality neighbour weighs 30x an unsolved
    row/col peer. Inequalities are what propagation cannot fully
    settle, so cells entangled in many of them are the informative
    branches (measured ~3x fewer nodes than MRV on minimal unique
    N=8 grids, at a higher per-node cost easy puzzles should not pay).
    """
    if budget is not None:
        budget[0] -= 1
        if budget[0] < 0:
            raise _Budget
    best = -1
    best_d = 0
    if nbr_w is None:
        best_cnt = 99
        best_deg = -1
        for i, d in enumerate(dom):
            if d & (d - 1):
                cnt = d.bit_count()
                if cnt < best_cnt or (cnt == best_cnt
                                       and abs(net[i]) > best_deg):
                    best_cnt = cnt
                    best_deg = abs(net[i])
                    best = i
                    best_d = d
    else:
        best_key = 1e18
        for i, d in enumerate(dom):
            if d & (d - 1):
                dd = 0
                for p, w in nbr_w[i]:
                    if dom[p] & (dom[p] - 1):
                        dd += w
                key = d.bit_count() / (dd + 1)
                if key < best_key:
                    best_key = key
                    best = i
                    best_d = d
    if best < 0:
        return dom
    bits = []
    d = best_d
    while d:
        bit = d & -d
        d ^= bit
        bits.append(bit)
    # Value order: a cell that must be smaller than many others probably
    # is small; one that must be larger than many probably is large.
    if net[best] < 0:
        bits.reverse()
    for bit in bits:
        nd = dom.copy()
        nd[best] = bit
        if propagate(nd, peers, units, full, out_e, in_e, [best]):
            r = search(nd, peers, units, full, out_e, in_e,
                       net, nbr_w, budget)
            if r is not None:
                return r
    return None


def solve_puzzle(n, givens, edges):
    peers, units, full = ctx_for(n)
    m = n * n
    out_e = [[] for _ in range(m)]
    in_e = [[] for _ in range(m)]
    for a, b in edges:
        out_e[a].append(b)
        in_e[b].append(a)

    # Longest-chain bounds through the inequality DAG (Kahn topo order).
    # lo[c] = 1 + longest chain of predecessors; hi[c] = n - longest
    # chain of successors. Bounds flow through empty cells.
    indeg = [len(in_e[c]) for c in range(m)]
    topo = [c for c in range(m) if indeg[c] == 0]
    lo = [1] * m
    head = 0
    while head < len(topo):
        c = topo[head]
        head += 1
        nxt = lo[c] + 1
        for b in out_e[c]:
            if lo[b] < nxt:
                lo[b] = nxt
            indeg[b] -= 1
            if indeg[b] == 0:
                topo.append(b)
    hi = [n] * m
    for c in reversed(topo):
        prv = hi[c] - 1
        for a in in_e[c]:
            if hi[a] > prv:
                hi[a] = prv

    dom = [0] * m
    for i in range(m):
        g = givens[i]
        if g:
            dom[i] = 1 << (g - 1)
        else:
            # bits lo[i]..hi[i]
            dom[i] = ((1 << hi[i]) - 1) ^ ((1 << (lo[i] - 1)) - 1)

    net = [len(out_e[i]) - len(in_e[i]) for i in range(m)]
    if not propagate(dom, peers, units, full, out_e, in_e, list(range(m))):
        return None
    try:
        return search(dom, peers, units, full, out_e, in_e,
                      net, None, [250])
    except _Budget:
        pass
    # Hard puzzle: restart with the strong branching heuristic.
    nbr_w = []
    for i in range(m):
        lst = [(p, 1) for p in peers[i]]
        lst += [(p, 30) for p in out_e[i]]
        lst += [(p, 30) for p in in_e[i]]
        nbr_w.append(lst)
    return search(dom, peers, units, full, out_e, in_e, net, nbr_w, None)


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    pos = 0
    t = nums[pos]
    pos += 1
    lines = []
    append = lines.append
    for _ in range(t):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        m = n * n
        givens = nums[pos:pos + m]
        pos += m
        edges = []
        for _ in range(k):
            r1 = nums[pos]
            c1 = nums[pos + 1]
            r2 = nums[pos + 2]
            c2 = nums[pos + 3]
            pos += 4
            edges.append((r1 * n + c1, r2 * n + c2))
        sol = solve_puzzle(n, givens, edges)
        # sol is a list of singleton bitmasks; value = bit_length
        for r in range(n):
            base = r * n
            append(" ".join(str(sol[base + c].bit_length())
                            for c in range(n)))
    return "\n".join(lines) + "\n"


def main():
    in_path = None
    try:
        for name in os.listdir("/input"):
            if name.endswith(".in"):
                in_path = "/input/" + name
                break
    except OSError:
        in_path = None
    if in_path is not None:
        with open(in_path, "rb") as f:
            data = f.read()
        out = solve(data)
        stem = os.path.basename(in_path)[:-3]
        os.makedirs("/output", exist_ok=True)
        with open("/output/" + stem + ".out", "w") as f:
            f.write(out)
    else:
        data = sys.stdin.buffer.read()
        sys.stdout.write(solve(data))


if __name__ == "__main__":
    main()
