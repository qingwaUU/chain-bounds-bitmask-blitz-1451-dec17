"""Futoshiki fastest solver: relevant-change, dirty-unit propagation.

Iteration 2: propagation does only work that can change something.

Bitmask domains + inequality chain bounds + arc consistency +
singleton cascade + hidden singles + MRV search, but propagation
only does work that can change something: a shrunken cell is
re-queued only when it became a singleton or its min/max moved
(the only changes peer elimination and arc pruning react to),
and hidden singles scan only units containing a changed cell.
Naked pairs run at the initial fixpoint; a node-budget restart
re-enables them everywhere if a puzzle turns hard.
Stdlib only (os/sys).
"""
import os
import sys

GREATER = [0] * 256
SMALLER = [0] * 256
LOW = [0] * 256
HIGH = [0] * 256
POP = [0] * 256
for _d in range(1, 256):
    GREATER[_d] = 255 & ~(((_d & -_d) << 1) - 1)
    SMALLER[_d] = (1 << (_d.bit_length() - 1)) - 1
    LOW[_d] = _d & -_d
    HIGH[_d] = 1 << (_d.bit_length() - 1)
    POP[_d] = _d.bit_count()

_CTX = {}


def ctx_for(n):
    ctx = _CTX.get(n)
    if ctx is not None:
        return ctx
    peers = []
    ubits = []
    for r in range(n):
        base = r * n
        for c in range(n):
            peers.append(tuple(
                [base + j for j in range(n) if j != c]
                + [i * n + c for i in range(n) if i != r]))
            ubits.append((1 << r) | (1 << (n + c)))
    units = tuple(
        [tuple(range(r * n, r * n + n)) for r in range(n)]
        + [tuple(i * n + c for i in range(n)) for c in range(n)])
    ctx = (peers, units, ubits, (1 << n) - 1)
    _CTX[n] = ctx
    return ctx


def propagate(dom, peers, units, ubits, full, out_e, in_e, stack,
              use_np, dirty):
    """Propagate to fixpoint in place. False on contradiction.

    stack: cells to (re)check for singleton/arc effects.
    dirty: bitmask of units needing a hidden-single scan.
    """
    push = stack.append
    pop = stack.pop
    while True:
        while stack:
            c = pop()
            d = dom[c]
            if not d:
                return False
            if d & (d - 1) == 0:  # singleton: eliminate from peers
                nd = ~d
                for p in peers[c]:
                    pd = dom[p]
                    if pd & d:
                        if pd == d:
                            return False
                        nd2 = pd & nd
                        dom[p] = nd2
                        dirty |= ubits[p]
                        if (nd2 & (nd2 - 1) == 0 or LOW[pd] == d
                                or HIGH[pd] == d):
                            push(p)
            # Arc consistency: c < b => b > min(c); a < c => a < max(c).
            greater = GREATER[d]
            for b in out_e[c]:
                bd = dom[b]
                nb = bd & greater
                if nb != bd:
                    if not nb:
                        return False
                    dom[b] = nb
                    dirty |= ubits[b]
                    if (nb & (nb - 1) == 0 or LOW[nb] != LOW[bd]
                            or HIGH[nb] != HIGH[bd]):
                        push(b)
            smaller = SMALLER[d]
            for a in in_e[c]:
                ad = dom[a]
                na = ad & smaller
                if na != ad:
                    if not na:
                        return False
                    dom[a] = na
                    dirty |= ubits[a]
                    if (na & (na - 1) == 0 or LOW[na] != LOW[ad]
                            or HIGH[na] != HIGH[ad]):
                        push(a)
        # Hidden singles, dirty units only (once/twice bit trick).
        dm = dirty
        dirty = 0
        while dm:
            bit = dm & -dm
            dm ^= bit
            unit = units[bit.bit_length() - 1]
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
                b = hs & -hs
                hs ^= b
                for c in unit:
                    if dom[c] & b:
                        if dom[c] != b:
                            dom[c] = b
                            dirty |= ubits[c]
                            push(c)
                        break
        if stack:
            continue
        if not use_np:
            return True
        # Naked pairs: two cells in a unit sharing the same
        # two-candidate domain lock those values out of the unit.
        changed = False
        for unit in units:
            seen = {}
            for c in unit:
                d = dom[c]
                x = d & (d - 1)
                if x and x & (x - 1) == 0:
                    seen[d] = seen.get(d, 0) + 1
            for mask, cnt in seen.items():
                if cnt > 2:
                    return False
                if cnt == 2:
                    keep = ~mask
                    for c in unit:
                        d = dom[c]
                        if d != mask and d & mask:
                            nd = d & keep
                            if not nd:
                                return False
                            dom[c] = nd
                            dirty |= ubits[c]
                            changed = True
                            if (nd & (nd - 1) == 0 or LOW[nd] != LOW[d]
                                    or HIGH[nd] != HIGH[d]):
                                push(c)
        if not changed:
            return True


class _Budget(Exception):
    pass


def search(dom, peers, units, ubits, full, out_e, in_e, net,
           use_np, budget):
    """MRV branch-and-propagate; ties by inequality degree.

    Values are tried small-first for cells that must be smaller
    than many others, large-first for the opposite. budget is a
    one-element node counter or None; running out raises _Budget
    so the caller can restart with naked pairs everywhere.
    """
    if budget is not None:
        budget[0] -= 1
        if budget[0] < 0:
            raise _Budget
    best = -1
    best_d = 0
    best_cnt = 99
    best_deg = -1
    for i, d in enumerate(dom):
        if d & (d - 1):
            cnt = POP[d]
            deg = net[i]
            if deg < 0:
                deg = -deg
            if cnt < best_cnt or (cnt == best_cnt and deg > best_deg):
                best_cnt = cnt
                best_deg = deg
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
    if net[best] < 0:
        bits.reverse()
    for bit in bits:
        nd = dom.copy()
        nd[best] = bit
        if propagate(nd, peers, units, ubits, full, out_e, in_e,
                     [best], use_np, ubits[best]):
            r = search(nd, peers, units, ubits, full, out_e, in_e,
                       net, use_np, budget)
            if r is not None:
                return r
    return None


def solve_puzzle(n, givens, edges):
    peers, units, ubits, full = ctx_for(n)
    m = n * n
    out_e = [[] for _ in range(m)]
    in_e = [[] for _ in range(m)]
    for a, b in edges:
        out_e[a].append(b)
        in_e[b].append(a)

    # Longest-chain bounds through the inequality DAG (Kahn topo):
    # lo[c] = 1 + longest predecessor chain, hi[c] = n - longest
    # successor chain. Bounds flow through empty cells.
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
    stack = []
    for i in range(m):
        g = givens[i]
        if g:
            dom[i] = 1 << (g - 1)
            stack.append(i)
        else:
            dom[i] = ((1 << hi[i]) - 1) ^ ((1 << (lo[i] - 1)) - 1)
    net = [len(out_e[i]) - len(in_e[i]) for i in range(m)]
    if not propagate(dom, peers, units, ubits, full, out_e, in_e,
                     stack, True, (1 << (2 * n)) - 1):
        return None
    try:
        return search(dom, peers, units, ubits, full, out_e, in_e,
                      net, False, [400])
    except _Budget:
        pass
    # Hard puzzle: restart with naked pairs at every node.
    return search(dom, peers, units, ubits, full, out_e, in_e,
                  net, True, None)


DIG = " 12345678"


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    pos = 1
    lines = []
    append = lines.append
    for _ in range(nums[0]):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        m = n * n
        givens = nums[pos:pos + m]
        pos += m
        edges = []
        for _ in range(k):
            edges.append((nums[pos] * n + nums[pos + 1],
                          nums[pos + 2] * n + nums[pos + 3]))
            pos += 4
        sol = solve_puzzle(n, givens, edges)
        vals = list(map(int.bit_length, sol))
        for r in range(n):
            append(" ".join(map(DIG.__getitem__, vals[r * n:r * n + n])))
    return "\n".join(lines) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    in_path = None
    try:
        for name in os.listdir(in_dir):
            if name.endswith(".in"):
                in_path = os.path.join(in_dir, name)
                break
    except OSError:
        in_path = None
    if in_path is not None:
        with open(in_path, "rb") as f:
            data = f.read()
        out = solve(data)
        stem = os.path.basename(in_path)[:-3]
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, stem + ".out"), "w") as f:
            f.write(out)
    else:
        sys.stdout.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
