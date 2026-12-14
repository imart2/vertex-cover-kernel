"""Exact minimum vertex cover size for a batch of undirected graphs.

Reads the single batch file in /input/<id>.in and writes one integer per
graph to /output/<id>.out (falls back to stdin/stdout when /input is absent,
for the public sample).  Pure standard library, deterministic.

Method (vertex cover = complement of a maximum independent set, alpha):
  * vertices are indexed by ascending degree when that ordering pays off,
    which strengthens both the greedy independent-set lower bound and the
    greedy colouring bound used by the search;
  * small graphs: branch on a maximum-degree vertex (take it into the
    independent set, or drop it), with degree <= 1 reductions;
  * sparse graphs: Koenig's theorem when bipartite (maximum matching),
    otherwise leaf reductions, connected-component splitting and a
    closed form for cycle components shrink the hard core;
  * the remaining core is solved as a maximum clique problem on the
    complement graph with a greedy-colouring bound (Tomita-style),
    over Python integer bitmasks.
Duplicate edges fold into the adjacency bitmasks; isolated vertices are
never counted in the cover.
"""

from os import environ, listdir


def _mis_branch(n, adj):
    """Alpha of a small graph by max-degree branching with leaf reductions."""
    closed = [adj[v] | (1 << v) for v in range(n)]
    active = 0
    for v in range(n):
        if adj[v]:
            active |= 1 << v
    if not active:
        return 0

    def rec(p):
        add = 0
        while p:
            leaf = -1
            best_v = -1
            best_d = -1
            q = p
            while q:
                lsb = q & -q
                v = lsb.bit_length() - 1
                q ^= lsb
                d = (adj[v] & p).bit_count()
                if d <= 1:
                    leaf = v
                    break
                if d > best_d:
                    best_d = d
                    best_v = v
            if leaf >= 0:
                add += 1
                p &= ~closed[leaf]
                continue
            a = rec(p & ~closed[best_v]) + 1
            b = rec(p ^ (1 << best_v))
            return add + (a if a > b else b)
        return add

    return active.bit_count() - rec(active)


def _bipartite_cover(n, adj):
    """Minimum vertex cover size if the graph is bipartite, else None.

    Koenig's theorem: the size equals a maximum matching, found here with
    Kuhn's augmenting-path search from the left colour class.
    """
    colour = [-1] * n
    for s in range(n):
        if colour[s] >= 0 or not adj[s]:
            continue
        colour[s] = 0
        queue = [s]
        for v in queue:
            nb = adj[v]
            while nb:
                lsb = nb & -nb
                u = lsb.bit_length() - 1
                nb ^= lsb
                if colour[u] < 0:
                    colour[u] = colour[v] ^ 1
                    queue.append(u)
                elif colour[u] == colour[v]:
                    return None
    match_r = [-1] * n

    def augment(u, seen):
        nb = adj[u]
        while nb:
            lsb = nb & -nb
            v = lsb.bit_length() - 1
            nb ^= lsb
            if seen[v]:
                continue
            seen[v] = True
            if match_r[v] < 0 or augment(match_r[v], seen):
                match_r[v] = u
                return True
        return False

    matching = 0
    for u in range(n):
        if colour[u] == 0 and adj[u] and augment(u, [False] * n):
            matching += 1
    return matching


def _core_alpha(n, adj, ordered):
    """Alpha via maximum clique on the complement, colouring bound.

    When `ordered` is true the vertices are already indexed by ascending
    degree, so the greedy independent set scans them in index order.
    """
    full = (1 << n) - 1
    cadj = [full ^ adj[v] ^ (1 << v) for v in range(n)]
    best = 0
    blocked = 0
    greedy = range(n) if ordered else sorted(
        range(n), key=lambda v: adj[v].bit_count())
    for v in greedy:
        if not blocked >> v & 1:
            best += 1
            blocked |= adj[v] | (1 << v)
    best = [best]

    def expand(p, depth):
        verts = []
        bounds = []
        v_append = verts.append
        b_append = bounds.append
        uncoloured = p
        colour = 0
        while uncoloured:
            colour += 1
            avail = uncoloured
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                v_append(v)
                b_append(colour)
                uncoloured ^= lsb
                avail &= ~cadj[v]
                avail &= ~lsb
        bound_best = best[0]
        for i in range(len(verts) - 1, -1, -1):
            if depth + bounds[i] <= bound_best:
                return
            v = verts[i]
            new_p = p & cadj[v]
            if new_p:
                expand(new_p, depth + 1)
                bound_best = best[0]
            elif depth + 1 > bound_best:
                bound_best = depth + 1
                best[0] = bound_best
            p ^= 1 << v

    expand(full, 0)
    return best[0]


def _solve_adj(n, adj, twice_edges, ordered):
    """Minimum vertex cover size from adjacency bitmasks."""
    verts = [v for v in range(n) if adj[v]]
    if not verts:
        return 0
    if len(verts) < n:
        index = {v: i for i, v in enumerate(verts)}
        sub = [0] * len(verts)
        for i, v in enumerate(verts):
            mask = 0
            nb = adj[v]
            while nb:
                lsb = nb & -nb
                mask |= 1 << index[lsb.bit_length() - 1]
                nb ^= lsb
            sub[i] = mask
        adj = sub
        n = len(verts)
    avg_deg = twice_edges / n
    if n <= 22:
        return _mis_branch(n, adj)
    if avg_deg > 7:
        return n - _core_alpha(n, adj, ordered)
    if avg_deg > 2.2:
        cover = _bipartite_cover(n, adj)
        if cover is not None:
            return cover
    # Leaf reductions: a degree-1 vertex is always in some maximum
    # independent set together with the removal of its only neighbour.
    remaining = (1 << n) - 1
    alpha_add = 0
    deg = [adj[v].bit_count() for v in range(n)]
    queue = [v for v in range(n) if deg[v] <= 1]
    while queue:
        v = queue.pop()
        if not remaining >> v & 1 or deg[v] > 1:
            continue
        if deg[v] == 0:
            alpha_add += 1
            remaining ^= 1 << v
            continue
        nb = adj[v] & remaining
        u = (nb & -nb).bit_length() - 1
        alpha_add += 1
        others = adj[u] & remaining & ~(1 << v)
        remaining &= ~((1 << v) | (1 << u))
        while others:
            lsb = others & -others
            w = lsb.bit_length() - 1
            others ^= lsb
            deg[w] -= 1
            if deg[w] <= 1:
                queue.append(w)
    if not remaining:
        return n - alpha_add
    # Split into connected components; alpha adds over components.
    comps = []
    rest = remaining
    while rest:
        seed = rest & -rest
        comp = seed
        frontier = seed
        while frontier:
            nxt = 0
            q = frontier
            while q:
                lsb = q & -q
                nxt |= adj[lsb.bit_length() - 1]
                q ^= lsb
            frontier = nxt & rest & ~comp
            comp |= frontier
        comps.append(comp)
        rest &= ~comp
    alpha = alpha_add
    for comp in comps:
        if comp == remaining and alpha_add == 0:
            alpha += _core_alpha(n, adj, ordered)
            continue
        vs = []
        q = comp
        while q:
            lsb = q & -q
            vs.append(lsb.bit_length() - 1)
            q ^= lsb
        if all(deg[v] == 2 for v in vs):  # a simple cycle
            alpha += len(vs) // 2
            continue
        index = {v: i for i, v in enumerate(vs)}
        sub = [0] * len(vs)
        for i, v in enumerate(vs):
            mask = 0
            nb = adj[v] & comp
            while nb:
                lsb = nb & -nb
                mask |= 1 << index[lsb.bit_length() - 1]
                nb ^= lsb
            sub[i] = mask
        alpha += _core_alpha(len(vs), sub, ordered)
    return n - alpha


def solve_graph(n, flat):
    """Minimum vertex cover size; flat is [u0, v0, u1, v1, ...]."""
    m = len(flat) // 2
    if m == 0:
        return 0
    if m < n or (n <= 22 and m < 2 * n) or m > 10 * n:
        adj = [0] * n
        it = iter(flat)
        for u in it:
            v = next(it)
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        return _solve_adj(n, adj, 2 * m, ordered=False)
    degs = [0] * n
    it = iter(flat)
    for u in it:
        degs[u] += 1
        degs[next(it)] += 1
    if max(degs) - min(degs) <= 1:
        # Near-regular: degree ordering cannot help, build directly.
        adj = [0] * n
        it = iter(flat)
        for u in it:
            v = next(it)
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        return _solve_adj(n, adj, 2 * m, ordered=True)
    # Counting-sort vertices by ascending degree, then build adjacency
    # in that indexing.
    buckets = [[] for _ in range(max(degs) + 1)]
    for v in range(n):
        buckets[degs[v]].append(v)
    index = [0] * n
    i = 0
    for bucket in buckets:
        for v in bucket:
            index[v] = i
            i += 1
    adj = [0] * n
    it = iter(flat)
    for u in it:
        iu = index[u]
        iv = index[next(it)]
        adj[iu] |= 1 << iv
        adj[iv] |= 1 << iu
    return _solve_adj(n, adj, 2 * m, ordered=True)


def solve_batch(data):
    """Answers for one batch file's bytes, as text (one integer per line)."""
    ints = list(map(int, data.split()))
    if not ints:
        return ""
    answers = []
    pos = 1
    for _ in range(ints[0]):
        n = ints[pos]
        m = ints[pos + 1]
        pos += 2
        answers.append(str(solve_graph(n, ints[pos:pos + 2 * m])))
        pos += 2 * m
    return "\n".join(answers) + "\n"


def main():
    in_dir = environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = listdir(in_dir)
    except OSError:
        names = []
    if names:
        name = names[0]
        with open(in_dir + "/" + name, "rb") as fh:
            data = fh.read()
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        with open(out_dir + "/" + out_name, "w") as fh:
            fh.write(solve_batch(data))
    else:
        import sys
        sys.stdout.write(solve_batch(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
