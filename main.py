import os

BIT = [1 << i for i in range(40)]


def greedy_alpha(adj, comp):
    """Lower bound on alpha: repeatedly take a minimum-degree vertex."""
    bc = int.bit_count
    best = 0
    mask = comp
    while mask:
        bv = -1
        bd = 99
        m = mask
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            d = bc(adj[v] & mask)
            if d < bd:
                bd = d
                bv = v
                if d == 0:
                    break
        best += 1
        mask &= ~adj[bv]
        mask &= ~BIT[bv]
    return best


def mis_sparse(adj0, comp, verts):
    """Exact alpha by branch and bound, tuned for sparse components.

    Reductions: a vertex of degree at most 1 is always taken; a vertex
    of degree 2 whose neighbours are adjacent is taken (dropping all
    three); otherwise it is folded, merging it and its two neighbours
    into one vertex joined to both neighbours' neighbours, which
    raises alpha by exactly one. Otherwise branch on a vertex of
    maximum degree (exclude it, or take it). A greedy clique cover of
    the remaining graph bounds further growth, since each clique
    contributes at most one vertex to an independent set.
    """
    bc = int.bit_count
    best = greedy_alpha(adj0, comp)
    if best == len(verts):
        return best

    def search(adj, mask, cur, BIT=BIT):
        nonlocal best
        while True:
            maxv = -1
            maxd = -1
            act = -1
            actd = -1
            m = mask
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                d = bc(adj[v] & mask)
                if d <= 2:
                    act = v
                    actd = d
                    break
                if d > maxd:
                    maxd = d
                    maxv = v
            if act < 0:
                break
            if actd <= 1:
                cur += 1
                mask &= ~adj[act]
                mask &= ~BIT[act]
                continue
            nb = adj[act] & mask
            la = nb & -nb
            a = la.bit_length() - 1
            b = (nb ^ la).bit_length() - 1
            if (adj[a] >> b) & 1:
                cur += 1
                mask &= ~(BIT[act] | BIT[a] | BIT[b])
                continue
            # Fold {act, a, b} into a (on a copy: other branches keep adj).
            adj = adj[:]
            newnb = (adj[a] | adj[b]) & mask & ~(BIT[act] | BIT[a] | BIT[b])
            adj[a] = newnb
            mm = newnb
            while mm:
                lsb = mm & -mm
                u = lsb.bit_length() - 1
                mm ^= lsb
                adj[u] = (adj[u] | BIT[a]) & ~(BIT[act] | BIT[b])
            mask &= ~(BIT[act] | BIT[b])
            cur += 1
        if not mask:
            if cur > best:
                best = cur
            return
        if cur + bc(mask) <= best:
            return
        limit = best - cur
        cover = 0
        rem = mask
        while rem:
            cover += 1
            if cover > limit:
                break
            cand = rem
            while cand:
                lsb = cand & -cand
                v = lsb.bit_length() - 1
                rem &= ~lsb
                cand &= adj[v]
        if cover <= limit:
            return
        search(adj, mask & ~BIT[maxv], cur)
        search(adj, mask & ~adj[maxv] & ~BIT[maxv], cur + 1)

    search(adj0, comp, 0)
    return best


def mis_dense(adj, comp, verts):
    """Exact alpha as a maximum clique of the complement graph.

    Bitmask branch and bound in the style of Tomita's MCQ / BBMC:
    candidates are greedily coloured (a colour class is a clique of
    the original graph), and a branch is pruned when its depth plus
    the colour bound cannot beat the incumbent. Vertices of degree
    at most 1 are taken first, as in mis_sparse.
    """
    bc = int.bit_count
    taken = 0
    mask = comp
    while True:
        leaf = -1
        m = mask
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            if bc(adj[v] & mask) <= 1:
                leaf = v
                break
        if leaf < 0:
            break
        taken += 1
        mask &= ~adj[leaf]
        mask &= ~BIT[leaf]
        if not mask:
            return taken
    verts = [v for v in verts if (mask >> v) & 1]
    comp = mask
    best = greedy_alpha(adj, comp)
    if best == len(verts):
        return taken + best
    cadj = [0] * 40
    for v in verts:
        cadj[v] = comp & ~adj[v] & ~BIT[v]

    def expand(P, depth, BIT=BIT):
        nonlocal best
        order = []
        colors = []
        uncolored = P
        color = 0
        while uncolored:
            color += 1
            avail = uncolored
            uncolored = 0
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                avail ^= lsb
                order.append(v)
                colors.append(color)
                uncolored |= avail & cadj[v]
                avail &= ~cadj[v]
        pref = [0] * (len(order) + 1)
        for i, v in enumerate(order):
            pref[i + 1] = pref[i] | BIT[v]
        for i in range(len(order) - 1, -1, -1):
            if depth + colors[i] <= best:
                return
            newP = pref[i] & cadj[order[i]]
            if newP:
                expand(newP, depth + 1)
            elif depth + 1 > best:
                best = depth + 1

    expand(comp, 0)
    return taken + best


def mis_size(adj, comp, verts):
    """Exact alpha of one component; strategy chosen by average degree."""
    bc = int.bit_count
    deg_sum = 0
    for v in verts:
        deg_sum += bc(adj[v] & comp)
    if deg_sum < 6 * len(verts):
        return mis_sparse(adj, comp, verts)
    return mis_dense(adj, comp, verts)


def cover_size(n, adj):
    """Minimum vertex cover size of one graph given adjacency bitmasks.

    Split into connected components. A bipartite component is solved
    exactly by Koenig's theorem (cover = maximum matching, found with
    Kuhn's algorithm); any other component via N - alpha from mis_size.
    """
    active = 0
    for v in range(n):
        if adj[v]:
            active |= BIT[v]
    total = 0
    remaining = active
    while remaining:
        seed = remaining & -remaining
        comp = seed
        frontier = seed
        while frontier:
            neigh = 0
            f = frontier
            while f:
                lsb = f & -f
                neigh |= adj[lsb.bit_length() - 1]
                f ^= lsb
            frontier = neigh & remaining & ~comp
            comp |= frontier
        remaining &= ~comp
        verts = []
        m = comp
        while m:
            lsb = m & -m
            verts.append(lsb.bit_length() - 1)
            m ^= lsb
        if len(verts) == 2:
            total += 1
            continue
        # Bipartite check by BFS colouring.
        color = [-1] * n
        left = []
        bip = True
        stack = [verts[0]]
        color[verts[0]] = 0
        while stack and bip:
            v = stack.pop()
            cv = color[v]
            if cv == 0:
                left.append(v)
            neigh = adj[v] & comp
            while neigh:
                lsb = neigh & -neigh
                u = lsb.bit_length() - 1
                neigh ^= lsb
                if color[u] < 0:
                    color[u] = 1 - cv
                    stack.append(u)
                elif color[u] == cv:
                    bip = False
                    break
        if bip:
            match_r = [-1] * n  # right vertex -> left vertex
            seen = [0] * n
            stamp = 0

            def augment(u, stamp):
                neigh = adj[u] & comp
                while neigh:
                    lsb = neigh & -neigh
                    w = lsb.bit_length() - 1
                    neigh ^= lsb
                    if seen[w] == stamp:
                        continue
                    seen[w] = stamp
                    if match_r[w] < 0 or augment(match_r[w], stamp):
                        match_r[w] = u
                        return True
                return False

            for u in left:
                stamp += 1
                if augment(u, stamp):
                    total += 1
            continue
        total += len(verts) - mis_size(adj, comp, verts)
    return total


def main():
    indir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    outdir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    for f in os.listdir(indir):
        if f.endswith(".in"):
            name = f
            break
    if name is None:
        name = os.listdir(indir)[0]
    with open(os.path.join(indir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    p = 0
    t = nums[p]
    p += 1
    ans = []
    for _ in range(t):
        n = nums[p]
        m = nums[p + 1]
        p += 2
        adj = [0] * n
        end = p + 2 * m
        for u, v in zip(nums[p:end:2], nums[p + 1:end:2]):
            adj[u] |= BIT[v]
            adj[v] |= BIT[u]
        p = end
        ans.append(str(cover_size(n, adj)))
    os.makedirs(outdir, exist_ok=True)
    out_name = name.rsplit(".", 1)[0] + ".out"
    with open(os.path.join(outdir, out_name), "w") as fh:
        fh.write("\n".join(ans) + "\n")


main()
