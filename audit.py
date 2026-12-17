"""Independent integer traversal of the projected MILP after preprocessing.

This shares the finite catalog, configuration generator, and packing routine
with search.py. It cross-checks the MILP step only. The traversal uses no
floating point operations. It is optional, and can grow exponentially.
"""

from collections import defaultdict


def traverse(W, H, k, dims, S, pack):
    # Ignore the two boundaries when finding connected components. Each
    # component is started at its least x, so its only input comes from x=0.
    # All interior vertices have nonempty inputs and outputs.
    by_edge = defaultdict(list)
    roots = []
    for x, groups in S.items():
        if x == 0:
            continue
        for group in groups:
            if all(a in (0, x) for a, b in group):
                roots.append((x, group))
            for edge in group:
                by_edge[x, edge].append(group)
    roots.sort()
    calls = 0

    def visit(active, fixed, floor, used, left, right):
        nonlocal calls
        calls += 1
        if not active:
            if len(used) == k:
                return (
                    left == right == H
                    and pack(W, H, dims, sorted(used.values())) is not None
                )
            if left == H or right == H:
                return False
            # Start another component in increasing order of its least x.
            options = ((x, g, x) for x, g in roots if x > floor and x not in fixed)
        else:
            # Satisfy a mandatory incidence with the shortest candidate list.
            x, edge = min(
                ((x, e) for x, es in active.items() for e in es),
                key=lambda pair: len(by_edge[pair]),
            )
            options = ((x, g, floor) for g in by_edge[x, edge] if active[x].issubset(g))

        for x, group, root in options:
            more = []
            for a, b in group:
                w = b - a
                other = b if x == a else a
                if 0 < other < root:
                    break
                if w in used:
                    if used[w] != (a, b):
                        break
                elif other in fixed:
                    break
                else:
                    more.append((a, b, other))
            else:
                if len(used) + len(more) > k:
                    continue
                l = left + sum(dims[b - a] for a, b, v in more if a == 0)
                r = right + sum(dims[b - a] for a, b, v in more if b == W)
                if l > H or r > H:
                    continue
                todo = active.copy()
                todo.pop(x, None)
                arcs = used.copy()
                for a, b, v in more:
                    arcs[b - a] = (a, b)
                    if 0 < v < W:
                        todo[v] = todo.get(v, set()) | {(a, b)}
                if visit(todo, fixed | {x}, root, arcs, l, r):
                    return True
        return False

    return visit({}, set(), 0, {}, 0, 0), calls
