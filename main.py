"""Exact minimum vertex cover size for batches of small graphs.

Strategy (chosen by local benchmarks on synthetic classes mirroring the
published hidden-test description):

* Split each graph into connected components and strip leaves/isolated
  vertices (a leaf is always in some maximum independent set, so taking
  it and deleting its neighbour is safe).
* Sparse cores, or cores rich in degree-2 vertices, go to a bitmask
  branch-and-reduce maximum-independent-set search with degree-2
  folding, component splitting and memoisation.
* Denser cores go to a bitmask branch-and-bound maximum-clique search
  on the complement graph (BBMC style): greedy colouring of the
  candidate set gives the bound, seeded with a minimum-degree greedy
  independent set as incumbent.

The answer for a graph is N - alpha, alpha the independence number.
Everything is integer bitmasks; standard library only.
"""

import os
import sys

sys.setrecursionlimit(10000)


def greedy_alpha(adj, mask):
    """Size of a greedy independent set, always taking a vertex of
    minimum degree inside the remaining candidate mask."""
    count = 0
    while mask:
        best_v = -1
        best_d = 99
        m = mask
        while m:
            bit = m & -m
            v = bit.bit_length() - 1
            m ^= bit
            d = (adj[v] & mask).bit_count()
            if d < best_d:
                best_d = d
                best_v = v
                if d == 0:
                    break
        count += 1
        mask &= ~((1 << best_v) | adj[best_v])
    return count


def alpha_clique(adj, n, mask):
    """Independence number of the induced subgraph on mask, computed as
    the clique number of its complement with a colouring bound."""
    cadj = [0] * n
    m = mask
    while m:
        bit = m & -m
        v = bit.bit_length() - 1
        m ^= bit
        cadj[v] = mask & ~adj[v] & ~bit
    # The greedy incumbent only pays for itself on larger cores; on a
    # small core the colouring search finds its own incumbent at once.
    best = [greedy_alpha(adj, mask) if mask.bit_count() >= 20 else 0]

    def expand(cand, cur):
        # Greedy colouring of cand in the complement graph: each colour
        # class is an independent set there (a clique in the original),
        # so cur + (number of classes) bounds any clique extension.
        classes = []
        uncoloured = cand
        while uncoloured:
            avail = uncoloured
            cls = 0
            while avail:
                bit = avail & -avail
                v = bit.bit_length() - 1
                cls |= bit
                uncoloured &= ~bit
                avail &= ~bit & ~cadj[v]
            classes.append(cls)
        for ci in range(len(classes) - 1, -1, -1):
            if cur + ci + 1 <= best[0]:
                return
            cls = classes[ci]
            while cls:
                bit = cls & -cls
                v = bit.bit_length() - 1
                cls ^= bit
                if cur + ci + 1 <= best[0]:
                    return
                nxt = cand & cadj[v]
                if nxt:
                    expand(nxt, cur + 1)
                elif cur + 1 > best[0]:
                    best[0] = cur + 1
                cand &= ~bit

    expand(mask, 0)
    return best[0]


def alpha_fold(adj_in, n, mask):
    """Independence number by branch-and-reduce: degree <= 1 vertices
    are taken, degree-2 vertices are folded into a single merged
    vertex, disconnected masks split, otherwise branch on a vertex of
    maximum degree (take it, or drop it)."""
    adj = list(adj_in) + [0] * 80
    alloc = [n]
    cache = {}

    def rec(mask):
        entry = mask
        add = 0
        folds = []
        while True:
            if not mask:
                result = add
                break
            if not (mask >> n) and mask in cache:
                result = add + cache[mask]
                break
            m = mask
            branch_v = -1
            branch_d = -1
            red_v = -1
            red_kind = 0
            red_nb = 0
            while m:
                bit = m & -m
                v = bit.bit_length() - 1
                m ^= bit
                nb = adj[v] & mask
                d = nb.bit_count()
                if d <= 1:
                    red_v, red_kind, red_nb = v, 1, nb
                    break
                if d == 2:
                    red_v, red_kind, red_nb = v, 2, nb
                    break
                if d > branch_d:
                    branch_d = d
                    branch_v = v
            if red_kind == 1:
                add += 1
                mask &= ~((1 << red_v) | red_nb)
                continue
            if red_kind == 2:
                x = (red_nb & -red_nb).bit_length() - 1
                y = (red_nb & (red_nb - 1)).bit_length() - 1
                if (adj[x] >> y) & 1:
                    # Neighbours adjacent: red_v itself can be taken.
                    add += 1
                    mask &= ~((1 << red_v) | red_nb)
                    continue
                # Fold red_v, x, y into one vertex f whose neighbourhood
                # is the union of the neighbours of x and y; then
                # alpha(G) = 1 + alpha(G'), G' the folded graph.
                f = alloc[0]
                alloc[0] += 1
                nb_f = ((adj[x] | adj[y]) & mask) & ~((1 << red_v) | red_nb)
                adj[f] = nb_f
                mm = nb_f
                while mm:
                    bit = mm & -mm
                    u = bit.bit_length() - 1
                    mm ^= bit
                    adj[u] |= 1 << f
                folds.append((f, nb_f))
                add += 1
                mask = (mask & ~((1 << red_v) | red_nb)) | (1 << f)
                continue
            # Split off one connected component if the mask fell apart.
            bit = mask & -mask
            comp = 0
            stack = bit
            while stack:
                b = stack & -stack
                stack ^= b
                if comp & b:
                    continue
                comp |= b
                stack |= adj[b.bit_length() - 1] & mask & ~comp
            if comp != mask:
                result = add + rec(comp) + rec(mask & ~comp)
                break
            take = 1 + rec(mask & ~((1 << branch_v) | adj[branch_v]))
            drop = rec(mask & ~(1 << branch_v))
            result = add + (take if take > drop else drop)
            break
        for f, nb_f in reversed(folds):
            mm = nb_f
            while mm:
                bit = mm & -mm
                u = bit.bit_length() - 1
                mm ^= bit
                adj[u] &= ~(1 << f)
            adj[f] = 0
        if folds:
            alloc[0] -= len(folds)
        elif not (entry >> n):
            cache[entry] = result
        return result

    return rec(mask)


def solve_one(n, adj):
    """Minimum vertex cover size of one graph given by adjacency masks."""
    alpha = 0
    rest = (1 << n) - 1
    while rest:
        # One connected component, by bitmask flood fill.
        comp = 0
        stack = rest & -rest
        while stack:
            bit = stack & -stack
            stack ^= bit
            if comp & bit:
                continue
            comp |= bit
            stack |= adj[bit.bit_length() - 1] & ~comp
        rest &= ~comp
        mask = comp
        # Strip isolated vertices and leaves with a degree queue:
        # taking a leaf deletes it and its only neighbour, which can
        # create new leaves; each vertex is processed once.
        deg = {}
        queue = []
        m = mask
        while m:
            bit = m & -m
            v = bit.bit_length() - 1
            m ^= bit
            d = (adj[v] & mask).bit_count()
            deg[v] = d
            if d <= 1:
                queue.append(v)
        while queue:
            v = queue.pop()
            bit = 1 << v
            if not (mask & bit) or deg[v] > 1:
                continue
            alpha += 1
            removed = bit | (adj[v] & mask)
            mask &= ~removed
            # Neighbours of removed vertices lose degree.
            mm = removed
            while mm:
                b = mm & -mm
                u = b.bit_length() - 1
                mm ^= b
                nb = adj[u] & mask
                while nb:
                    bb = nb & -nb
                    w = bb.bit_length() - 1
                    nb ^= bb
                    deg[w] -= 1
                    if deg[w] <= 1:
                        queue.append(w)
        if not mask:
            continue
        k = mask.bit_count()
        if k == 1:
            alpha += 1
            continue
        degsum = 0
        deg2 = 0
        m = mask
        while m:
            bit = m & -m
            d = (adj[bit.bit_length() - 1] & mask).bit_count()
            m ^= bit
            degsum += d
            if d == 2:
                deg2 += 1
        if degsum == k * (k - 1):
            alpha += 1  # complete core: independence number 1
        elif k >= 12 and (degsum <= 3.2 * k or deg2 >= 0.08 * k):
            alpha += alpha_fold(adj, n, mask)
        else:
            alpha += alpha_clique(adj, n, mask)
    return n - alpha


def run(data):
    ints = list(map(int, data.split()))
    if not ints:
        return b""
    t = ints[0]
    i = 1
    out = []
    append = out.append
    for _ in range(t):
        n = ints[i]
        m = ints[i + 1]
        i += 2
        adj = [0] * n
        end = i + 2 * m
        while i < end:
            u = ints[i]
            v = ints[i + 1]
            i += 2
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        append(str(solve_one(n, adj)))
    return ("\n".join(out) + "\n").encode()


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    try:
        names = sorted(os.listdir(in_dir))
    except OSError:
        names = []
    if names:
        name = names[0]
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
        result = run(data)
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        path = os.path.join(out_dir, out_name)
        with open(path, "wb") as fh:
            fh.write(result)
        os.chmod(path, 0o644)
    else:
        # No mounted input (local sample check): read stdin, print.
        sys.stdout.write(run(sys.stdin.buffer.read()).decode())


if __name__ == "__main__":
    main()
