"""Exact minimum vertex cover size for a batch of graphs (N <= 40).

Reads the single batch file in /input and writes one answer per graph to
/output/<id>.out, as the harness requires (stdin/stdout are not used in
grading; a stdin fallback exists only for local testing).

Method, per graph:
  * adjacency as Python-int bitmasks (duplicate/reversed edges collapse);
  * split into connected components with a bitset BFS that also 2-colours
    each component;
  * bipartite components (incl. forests) are solved exactly by Koenig's
    theorem: minimum vertex cover = maximum matching (greedy + Kuhn);
  * other components: minimum vertex cover = |V| - maximum independent
    set, and a maximum independent set is a maximum clique of the
    complement graph, found by Tomita-style branch and bound with a
    greedy-colouring bound over bitmask colour classes.  Vertices are
    relabelled by ascending degree first (when degrees vary and the
    component is not dense), which makes the colouring bound much
    tighter; a greedy clique from each of the lowest-degree seeds gives
    the initial lower bound.
Everything is exact; there is no time-based cutoff.
"""
import os
import sys

sys.setrecursionlimit(10000)


def _matching_cover(adj, mask, black):
    """Size of a maximum matching in a bipartite component (= min cover)."""
    left = []
    m = black
    while m:
        b = m & -m
        left.append(b.bit_length() - 1)
        m ^= b
    left.sort(key=lambda v: (adj[v] & mask).bit_count())
    match_r = {}
    matched_l = set()
    for u in left:  # greedy matching first
        nb = adj[u] & mask
        while nb:
            b = nb & -nb
            w = b.bit_length() - 1
            nb ^= b
            if w not in match_r:
                match_r[w] = u
                matched_l.add(u)
                break

    def augment(u, seen):
        nb = adj[u] & mask
        while nb:
            b = nb & -nb
            w = b.bit_length() - 1
            nb ^= b
            if w in seen:
                continue
            seen.add(w)
            if w not in match_r or augment(match_r[w], seen):
                match_r[w] = u
                return True
        return False

    total = len(match_r)
    for u in left:
        if u not in matched_l and augment(u, set()):
            total += 1
    return total


def _max_clique(comp, mask, seeds):
    """Maximum clique size in the graph whose adjacency masks are `comp`,
    restricted to `mask`.  `seeds` are vertices (best first) for the
    greedy lower bound."""
    best = 0
    for v in seeds:
        cand = mask & comp[v]
        c = 1
        while cand:
            b = cand & -cand
            cand &= comp[b.bit_length() - 1]
            c += 1
        if c > best:
            best = c
    box = [best]

    def expand(cmask, depth):
        # Greedy colouring of cmask into colour classes (bitmasks).
        classes = []
        p = cmask
        while p:
            q = p
            cls = 0
            while q:
                b = q & -q
                v = b.bit_length() - 1
                cls |= b
                p &= ~b
                q &= ~b
                q &= ~comp[v]
            classes.append(cls)
        bb = box[0]
        for ci in range(len(classes) - 1, -1, -1):
            if depth + ci + 1 <= bb:
                return
            cls = classes[ci]
            while cls:
                b = cls & -cls
                v = b.bit_length() - 1
                cls ^= b
                new = cmask & comp[v]
                if new:
                    expand(new, depth + 1)
                    bb = box[0]
                    if depth + ci + 1 <= bb:
                        return
                elif depth + 1 > bb:
                    bb = depth + 1
                    box[0] = bb
                cmask &= ~b

    expand(mask, 0)
    return box[0]


def _component_cover(adj, comp_global, mask):
    """Minimum vertex cover size of one non-bipartite component."""
    verts = []
    s = mask
    while s:
        b = s & -s
        verts.append(b.bit_length() - 1)
        s ^= b
    sz = len(verts)
    degs = [(adj[v] & mask).bit_count() for v in verts]
    lo = min(degs)
    hi = max(degs)
    if lo != hi and sum(degs) <= 22 * sz:
        # Relabel by ascending degree: colouring then visits the
        # complement's highest-degree vertices first, tightening the bound.
        order = sorted(range(sz), key=degs.__getitem__)
        pos = [0] * 64  # indexed by original vertex id (< 40)
        for i, j in enumerate(order):
            pos[verts[j]] = i
        full = (1 << sz) - 1
        comp = [0] * sz
        for i, j in enumerate(order):
            m = adj[verts[j]] & mask
            nm = 0
            while m:
                b = m & -m
                nm |= 1 << pos[b.bit_length() - 1]
                m ^= b
            comp[i] = full & ~nm & ~(1 << i)
        return sz - _max_clique(comp, full, range(min(8, sz)))
    seeds = [verts[j] for j in sorted(range(sz), key=degs.__getitem__)[:8]]
    return sz - _max_clique(comp_global, mask, seeds)


def solve_graph(n, adj):
    if n == 0:
        return 0
    full = (1 << n) - 1
    comp_global = None
    total = 0
    remaining = full
    while remaining:
        # Bitset BFS: one component, 2-colouring it on the way.
        seed = remaining & -remaining
        black = seed
        white = 0
        comp_mask = seed
        frontier = seed
        bip = True
        cur_black = True
        while frontier:
            nb = 0
            f = frontier
            while f:
                b = f & -f
                nb |= adj[b.bit_length() - 1]
                f ^= b
            if bip and nb & (black if cur_black else white):
                bip = False
            new = nb & remaining & ~comp_mask
            if bip:
                if cur_black:
                    white |= new
                else:
                    black |= new
            comp_mask |= new
            frontier = new
            cur_black = not cur_black
        remaining &= ~comp_mask
        if comp_mask & (comp_mask - 1) == 0:
            continue  # isolated vertex: never in a minimum cover
        if bip:
            total += _matching_cover(adj, comp_mask, black)
        else:
            if comp_global is None:
                comp_global = [full & ~adj[v] & ~(1 << v) for v in range(n)]
            total += _component_cover(adj, comp_global, comp_mask)
    return total


def solve_batch(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    t = nums[0]
    i = 1
    out = []
    for _ in range(t):
        n = nums[i]
        m = nums[i + 1]
        i += 2
        adj = [0] * n
        for _ in range(m):
            u = nums[i]
            v = nums[i + 1]
            i += 2
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        out.append(str(solve_graph(n, adj)))
    return ("\n".join(out) + "\n").encode()


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
        result = solve_batch(data)
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        os.makedirs("/output", exist_ok=True)
        with open("/output/" + out_name, "wb") as fh:
            fh.write(result)
    else:  # local testing only; grading always provides /input
        sys.stdout.buffer.write(solve_batch(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
