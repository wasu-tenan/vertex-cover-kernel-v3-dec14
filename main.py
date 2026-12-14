"""Exact minimum vertex cover sizes for batches of small graphs.

Minimum vertex cover = n - maximum independent set.  The maximum
independent set is found with a bitmask branch-and-bound in the style of
Tomita's MCS maximum-clique search, run in complement form: candidate
sets are Python int bitmasks, the upper bound is a greedy clique cover
of the candidates (colouring the complement graph) with a colour
cutoff, and the initial lower bound is a greedy independent set
improved by (1,2)-swaps.  Only the critical colour class (the one that
could beat the incumbent by one) and the uncoloured remainder past the
cutoff are ever branched on, so no colour order list is built.
Isolated vertices and leaves are reduced away first, vertices are
relabelled by increasing degree when that is cheap, disconnected
graphs are split into components, and bipartite graphs are solved
directly by Koenig's theorem (maximum matching).
"""
import os

BIT = [1 << i for i in range(64)]


def _relabel(n, adj, order):
    """Adjacency masks with vertices permuted to `order` (a subset is
    allowed when adj has no edges from `order` to outside it)."""
    pos = [0] * n
    for i, v in enumerate(order):
        pos[v] = i
    new = [0] * len(order)
    for i, v in enumerate(order):
        m = adj[v]
        nm = 0
        while m:
            b = m & -m
            nm |= BIT[pos[b.bit_length() - 1]]
            m ^= b
        new[i] = nm
    return new


def _prepare(n, adj):
    """Strip isolated vertices and leaves; relabel by degree if cheap.

    Returns (n, adj, base, deg_sum): base independent-set vertices were
    taken by the reductions, so alpha(original) = base + alpha(graph).
    """
    deg = [a.bit_count() for a in adj]
    keep = [v for v in range(n) if deg[v]]
    base = n - len(keep)
    if base:
        if not keep:
            return 0, [], base, 0
        adj = _relabel(n, adj, keep)
        n = len(keep)
        deg = [a.bit_count() for a in adj]
    if min(deg) <= 1:
        full = (1 << n) - 1
        non = [full ^ adj[v] ^ BIT[v] for v in range(n)]
        alive_mask = full
        d = deg[:]
        alive = [True] * n
        stack = [v for v in range(n) if d[v] <= 1]
        taken = 0
        while stack:
            v = stack.pop()
            if not alive[v] or d[v] > 1:
                continue
            taken += 1
            rem = adj[v] & alive_mask
            alive_mask &= non[v]
            alive[v] = False
            if rem:
                u = rem.bit_length() - 1
                alive[u] = False
                m = adj[u] & alive_mask
                while m:
                    b = m & -m
                    w = b.bit_length() - 1
                    d[w] -= 1
                    if d[w] <= 1:
                        stack.append(w)
                    m ^= b
        base += taken
        if not alive_mask:
            return 0, [], base, 0
        keep = [v for v in range(n) if (alive_mask >> v) & 1]
        if len(keep) < n:
            adj = _relabel(n, [a & alive_mask for a in adj], keep)
            n = len(keep)
            deg = [a.bit_count() for a in adj]
    deg_sum = sum(deg)
    # Relabel by increasing degree: colouring then picks low-degree
    # vertices first, which tightens the clique-cover bound.  Skip when
    # the graph is regular (no information) or dense (relabel cost).
    if min(deg) != max(deg) and deg_sum <= 16 * n:
        order = sorted(range(n), key=deg.__getitem__)
        adj = _relabel(n, adj, order)
    return n, adj, base, deg_sum


def _greedy_seed(adj, non, full):
    """Greedy independent set (lowest label first) plus (1,2)-swaps."""
    q = full
    s = 0
    while q:
        b = q & -q
        s |= b
        q &= non[b.bit_length() - 1]
    while True:
        seen = 0
        twice = 0
        r = s
        while r:
            b = r & -r
            r ^= b
            a = adj[b.bit_length() - 1]
            twice |= seen & a
            seen |= a
        exactly_one = seen & ~twice & ~s & full
        swapped = False
        r = s
        while r and not swapped:
            b = r & -r
            r ^= b
            cand = exactly_one & adj[b.bit_length() - 1]
            while cand:
                bb = cand & -cand
                cand ^= bb
                partners = cand & non[bb.bit_length() - 1]
                if partners:
                    s = (s & ~b) | bb | (partners & -partners)
                    swapped = True
                    break
        if not swapped:
            return s.bit_count()


def _alpha_search(n, adj):
    """Maximum independent set size by colour-bound branch and bound."""
    full = (1 << n) - 1
    non = [full ^ adj[v] ^ BIT[v] for v in range(n)]
    best = _greedy_seed(adj, non, full)

    def expand(p, depth, adj=adj, non=non, bit=BIT):
        nonlocal best
        if depth > best:
            best = depth
        if depth + p.bit_count() <= best:
            return
        limit = best - depth
        q = p
        color = 0
        critical = 0
        dumped = 0
        while q:
            color += 1
            if color > limit + 1:
                # Colour cutoff: the remainder is branched uncoloured.
                dumped = q
                break
            avail = q
            cmask = 0
            while avail:
                b = avail & -avail
                cmask |= b
                avail &= adj[b.bit_length() - 1]
            q &= ~cmask
            if color == limit + 1:
                critical = cmask
        if color <= limit:
            return
        best_at_entry = best
        cmask = dumped
        while cmask:
            v = cmask.bit_length() - 1
            b = bit[v]
            cmask &= ~b
            new_p = p & non[v]
            if new_p:
                expand(new_p, depth + 1)
            elif depth + 1 > best:
                best = depth + 1
            p &= ~b
        cmask = critical
        while cmask:
            if best > best_at_entry:
                return
            v = cmask.bit_length() - 1
            b = bit[v]
            cmask &= ~b
            new_p = p & non[v]
            if new_p:
                expand(new_p, depth + 1)
            elif depth + 1 > best:
                best = depth + 1
            p &= ~b

    expand(full, 0)
    return best


def _matching_alpha(n, adj, left):
    """Alpha of a bipartite graph by Koenig: n - maximum matching."""
    match_r = [-1] * n
    match_l = [-1] * n
    r = left
    while r:
        b = r & -r
        u = b.bit_length() - 1
        r ^= b
        cand = adj[u]
        while cand:
            bb = cand & -cand
            v = bb.bit_length() - 1
            cand ^= bb
            if match_r[v] < 0:
                match_r[v] = u
                match_l[u] = v
                break

    def augment(u, vis):
        m = adj[u]
        while m:
            b = m & -m
            v = b.bit_length() - 1
            m ^= b
            if vis[v]:
                continue
            vis[v] = True
            if match_r[v] < 0 or augment(match_r[v], vis):
                match_r[v] = u
                match_l[u] = v
                return True
        return False

    matching = 0
    r = left
    while r:
        b = r & -r
        u = b.bit_length() - 1
        r ^= b
        if match_l[u] >= 0 or augment(u, [False] * n):
            matching += 1
    return n - matching


def alpha(n0, adj0):
    """Size of a maximum independent set."""
    n, adj, base, deg_sum = _prepare(n0, adj0)
    if n == 0:
        return base
    if deg_sum <= 16 * n:
        # One flood fill finds the connected components and, when the
        # graph is bipartite, a two-colouring for Koenig's theorem.
        full = (1 << n) - 1
        seen = 0
        comps = []
        left = 0
        bipartite = True
        while seen != full:
            rem = full & ~seen
            frontier = rem & -rem
            cmask = 0
            side = 0
            while frontier:
                cmask |= frontier
                if side == 0:
                    left |= frontier
                nxt = 0
                r = frontier
                while r:
                    b = r & -r
                    nxt |= adj[b.bit_length() - 1]
                    r ^= b
                if bipartite and nxt & (left if side == 0 else cmask & ~left):
                    bipartite = False
                frontier = nxt & ~cmask & ~seen
                side ^= 1
            seen |= cmask
            comps.append(cmask)
        if len(comps) > 1:
            total = base
            for cmask in comps:
                verts = [v for v in range(n) if (cmask >> v) & 1]
                total += alpha(len(verts), _relabel(n, adj, verts))
            return total
        if bipartite:
            return base + _matching_alpha(n, adj, left)
    return base + _alpha_search(n, adj)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    if name is None:
        name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    answers = []
    i = 1
    bit = BIT
    for _ in range(nums[0]):
        n = nums[i]
        m = nums[i + 1]
        i += 2
        adj = [0] * n
        seg = nums[i:i + 2 * m]
        i += 2 * m
        for u, v in zip(seg[::2], seg[1::2]):
            adj[u] |= bit[v]
            adj[v] |= bit[u]
        answers.append(str(n - alpha(n, adj)))
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
