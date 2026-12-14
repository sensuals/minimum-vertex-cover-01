import os


def cover_size(n, adj):
    # Exact minimum vertex cover = n - maximum independent set.
    # Branch on a vertex of most neighbours: it joins the independent
    # set (its neighbours leave) or it leaves alone. Vertices with at
    # most one neighbour left are always taken into the set.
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

    search((1 << n) - 1, 0)
    return n - best[0]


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
