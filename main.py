import os


PERM = (17, 3, 29, 8, 36, 12, 24, 1, 33, 20, 6, 39, 14, 27, 10, 31, 5, 22,
        38, 15, 2, 26, 19, 34, 9, 23, 0, 30, 13, 37, 7, 21, 35, 11, 28, 4,
        32, 16, 25, 18)


def greedy_independent(n, adj):
    # Lower bound on the independent set: greedy passes in a few
    # fixed orders, cheapest first (fewest neighbours).
    best = 0
    orders = [sorted(range(n), key=lambda v: adj[v].bit_count()),
              [v for v in PERM if v < n]]
    for order in orders:
        blocked = 0
        cnt = 0
        for v in order:
            if not (blocked >> v) & 1:
                cnt += 1
                blocked |= (1 << v) | adj[v]
        if cnt > best:
            best = cnt
    return best


def clique_cover_search(n, adj):
    # Maximum independent set as a maximum clique of the complement
    # graph, Tomita-style: greedy colouring of the candidates bounds
    # how many more vertices any clique below can still add.
    full = (1 << n) - 1
    cadj = [full & ~adj[v] & ~(1 << v) for v in range(n)]
    best = greedy_independent(n, adj)

    def expand(cand, depth):
        nonlocal best
        order = []
        colors = []
        rest = cand
        color = 0
        while rest:
            color += 1
            avail = rest
            while avail:
                low = avail & -avail
                v = low.bit_length() - 1
                order.append(v)
                colors.append(color)
                rest &= ~low
                avail &= ~low & ~cadj[v]
        for i in range(len(order) - 1, -1, -1):
            if depth + colors[i] <= best:
                return
            v = order[i]
            new = cand & cadj[v]
            if new:
                expand(new, depth + 1)
            elif depth + 1 > best:
                best = depth + 1
            cand &= ~(1 << v)

    expand(full, 0)
    return n - best


def branch_cover(n, adj, alive):
    # Exact minimum vertex cover of the induced subgraph on alive,
    # as |alive| - maximum independent set. Branch on a vertex of
    # most neighbours: it joins the independent set (its neighbours
    # leave) or it leaves alone. Vertices with at most one neighbour
    # left are always taken into the set.
    best = [0]

    def search(alive, taken):
        while alive:
            pick = -1
            pick_deg = 1
            rest = alive
            while rest:
                low = rest & -rest
                v = low.bit_length() - 1
                deg = (adj[v] & alive).bit_count()
                if deg <= 1:
                    taken += 1
                    alive &= ~(low | adj[v])
                    pick = -2
                    break
                if deg > pick_deg:
                    pick_deg = deg
                    pick = v
                rest ^= low
            if pick == -2:
                continue
            if taken + alive.bit_count() <= best[0]:
                return
            low = 1 << pick
            search(alive & ~(low | adj[pick]), taken + 1)
            search(alive & ~low, taken)
            return
        if taken > best[0]:
            best[0] = taken

    search(alive, 0)
    return alive.bit_count() - best[0]


def sparse_cover(n, adj):
    # Sparse graphs split into components; a bipartite component is
    # settled by Koenig's theorem (cover = maximum matching), the
    # rest by the branch search above.
    total = 0
    alive = (1 << n) - 1
    while alive:
        low = alive & -alive
        comp = low
        frontier = low
        while frontier:
            nb = 0
            f = frontier
            while f:
                bit = f & -f
                nb |= adj[bit.bit_length() - 1]
                f ^= bit
            frontier = nb & alive & ~comp
            comp |= frontier
        alive &= ~comp
        if comp == low:
            continue
        color = {}
        start = low.bit_length() - 1
        color[start] = 0
        frontier = low
        seen = low
        parity = 0
        bipartite = True
        while frontier and bipartite:
            nxt = 0
            f = frontier
            while f:
                bit = f & -f
                nb = adj[bit.bit_length() - 1] & comp
                if nb & frontier:
                    bipartite = False
                    break
                nxt |= nb
                f ^= bit
            if not bipartite:
                break
            nxt &= ~seen
            g = nxt
            while g:
                bit = g & -g
                v = bit.bit_length() - 1
                if adj[v] & nxt:
                    bipartite = False
                    break
                color[v] = parity ^ 1
                g ^= bit
            parity ^= 1
            frontier = nxt
            seen |= nxt
        if not bipartite:
            total += branch_cover(n, adj, comp)
            continue
        match_r = {}

        def augment(u, visited):
            nb = adj[u] & comp
            while nb:
                bit = nb & -nb
                w = bit.bit_length() - 1
                nb ^= bit
                if w in visited:
                    continue
                visited.add(w)
                if w not in match_r or augment(match_r[w], visited):
                    match_r[w] = u
                    return True
            return False

        rest = comp
        while rest:
            bit = rest & -rest
            v = bit.bit_length() - 1
            rest ^= bit
            if color[v] == 0 and augment(v, set()):
                total += 1
    return total


def degree_order(n, adj, degs):
    # Relabel vertices by degree, cheapest first. The clique search
    # colours candidates in label order, so low-degree vertices get
    # coloured first and the bound prunes far earlier on graphs whose
    # degrees are uneven; on regular graphs it changes nothing.
    order = sorted(range(n), key=degs.__getitem__)
    pos = [0] * n
    for i, v in enumerate(order):
        pos[v] = i
    adj2 = [0] * n
    for i, v in enumerate(order):
        rest = adj[v]
        mapped = 0
        while rest:
            low = rest & -rest
            mapped |= 1 << pos[low.bit_length() - 1]
            rest ^= low
        adj2[i] = mapped
    return adj2


def cover_size(n, adj):
    if n <= 24:
        return branch_cover(n, adj, (1 << n) - 1)
    degs = [a.bit_count() for a in adj]
    total = sum(degs)
    if total < 4 * n:
        return sparse_cover(n, adj)
    if total < 10 * n:
        spread = sum(d * d for d in degs) * n - total * total
        if spread > 0.25 * n * n:
            adj = degree_order(n, adj, degs)
    return clique_cover_search(n, adj)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    pos = 1
    answers = []
    for _ in range(nums[0]):
        n, m = nums[pos], nums[pos + 1]
        pos += 2
        adj = [0] * n
        for _ in range(m):
            u, v = nums[pos], nums[pos + 1]
            pos += 2
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        answers.append(str(cover_size(n, adj)))
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(answers) + "\n")


main()
