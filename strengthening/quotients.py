"""Project a k-piece perfect partition onto exceptional seam balances modulo p.

Assume k/2 < p <= k-2, p prime. Use an axis with exactly p positive
valuation differences and k-p unit differences. Return possible multisets
of the latter residues and the actual, signed equations on the unit tiles.
Only standard Python libraries are needed.
"""

import argparse
import collections
import json
from itertools import combinations, permutations, product
from math import comb


def outside_graphs(q, edge_count):
    """Simple connected graphs on 0..q-1, with automorphisms, one per type."""
    pairs = list(combinations(range(q), 2))
    permute = list(permutations(range(q)))
    index = {uv: 1 << i for i, uv in enumerate(pairs)}
    seen = set()
    for edges in combinations(pairs, edge_count):
        mask = sum(index[e] for e in edges)
        if mask in seen:
            continue
        autos = []
        for perm in permute:
            image = sum(index[tuple(sorted((perm[i], perm[j])))] for i, j in edges)
            seen.add(image)
            if image == mask:
                autos.append(perm)
        reach = {0}
        for _ in range(q):
            for i, j in edges:
                if i in reach or j in reach:
                    reach.update((i, j))
        if len(reach) == q:
            yield edges, autos


def compositions(parts, n):
    if n < 0:
        return
    if parts == 1:
        yield (n,)
        return
    for i in range(n + 1):
        for u in compositions(parts - 1, n - i):
            yield (i,) + u


def quotients(k, p):
    """One representative for each candidate quotient with a marked edge."""
    b = k + 1 - p
    for q in range(1, (2 * b - 3) // 3 + 1):
        # Vertex q is the contracted center. There are t edges away from it.
        for t in range(max(q - 1, 3 * q - b), min(b - 3, comb(q, 2)) + 1):
            for edges, autos in outside_graphs(q, t):
                base = [max(0, 3 - sum(i in e for e in edges)) for i in range(q)]
                for extras in compositions(q, b - t - sum(base)):
                    counts = tuple(a + x for a, x in zip(base, extras))
                    if any(tuple(counts[i] for i in a) < counts for a in autos):
                        continue
                    # Check all cuts separating a set of outsiders from the center.
                    if any(
                        sum(counts[i] for i in range(q) if m >> i & 1)
                        + sum((m >> i ^ m >> j) & 1 for i, j in edges)
                        < 3
                        for m in range(1, 1 << q)
                    ):
                        continue
                    stabilizer = [
                        a + (q,) for a in autos if tuple(counts[i] for i in a) == counts
                    ]
                    all_edges = {(i, j): 1 for i, j in edges}
                    all_edges.update({(i, q): n for i, n in enumerate(counts) if n})
                    for s, t0 in all_edges:
                        if any(
                            tuple(sorted((a[s], a[t0]))) < (s, t0) for a in stabilizer
                        ):
                            continue
                        yield q, all_edges, s, t0


def labels(k, p, q, bundles, s, t):
    """Solve balance equations in F_p with the marked terminals normalized."""
    adj = [[] for _ in range(q + 1)]
    for (i, j), n in bundles.items():
        c = (n - (k + 1) * ((i, j) == (s, t))) % p
        adj[i].append((j, c))
        adj[j].append((i, c))
    inv = [0] + [pow(i, -1, p) for i in range(1, p)]
    a = [None] * (q + 1)
    a[s] = 0
    a[t] = 1

    def visit():
        best = -1
        free = None
        forced = None
        for i, nb in enumerate(adj):
            x = a[i]
            if x is None:
                c = sum(a[j] is not None for j, _ in nb)
                if c > best:
                    free, best = i, c
                continue
            total, missing = 0, []
            for j, c in nb:
                if a[j] is None:
                    missing.append((j, c))
                elif a[j] == x:
                    return
                else:
                    total += c * inv[(x - a[j]) % p]
            total %= p
            if not missing and total:
                return
            if len(missing) == 1:
                j, c = missing[0]
                if c:
                    if not total:
                        return
                    forced = j, (x + c * inv[total]) % p
                elif total:
                    return
        if free is None:
            yield tuple(a)
            return
        if forced:
            i, x = forced
            a[i] = x
            yield from visit()
            a[i] = None
        else:
            used = {a[j] for j, _ in adj[free]}
            for x in range(p):
                if x not in used:
                    a[free] = x
                    yield from visit()
            a[free] = None

    yield from visit()


def orders(q, bundles, s, t):
    """Enumerate possible signs, suppressing permutations in parallel bundles."""
    choices = []
    for (i, j), n in bundles.items():
        n -= (i, j) == (s, t)
        if not n:
            continue
        if (i == s and s < q) or (j == t and t < q):
            counts = [n]
        elif (j == s and s < q) or (i == t and t < q):
            counts = [0]
        else:
            counts = range(n + 1)
        choices.append([((i, j),) * m + ((j, i),) * (n - m) for m in counts])
    for choice in product(*choices):
        arcs = sum(choice, ())
        heads = {j for i, j in arcs}
        tails = {i for i, j in arcs}
        if any(
            i not in heads and i != s or i not in tails and i != t for i in range(q)
        ):
            continue
        # Strict increase gives a partial order on outside coordinates.
        later = [{j for u, j in arcs if i == u and j < q} for i in range(q)]
        for i, successors in enumerate(later):
            for row in later:
                if i in row:
                    row.update(successors)
        if any(i in row for i, row in enumerate(later)):
            continue
        # If the source is outside, the smallest coordinate in C must get
        # an incoming arc from an even earlier outsider. The earliest
        # contact cannot receive from C. Reverse for the sink.
        into = {i for i, j in arcs if j == q}
        out = {j for i, j in arcs if i == q}
        touch = into | out
        if s < q and not any(all(i not in later[j] for j in touch) for i in into - out):
            continue
        if t < q and not any(not (later[i] & touch) for i in out - into):
            continue
        yield arcs


def cases(k, p, counts):
    assert 2 * p > k and p <= k - 2 and all(p % j for j in range(2, p))
    for q, edges, s, t in quotients(k, p):
        counts["incidences"] += 1
        solutions = list(labels(k, p, q, edges, s, t))
        if solutions:
            counts["solvable"] += 1
        counts["field_solutions"] += len(solutions)
        for arcs in orders(q, edges, s, t) if solutions else ():
            for a in solutions:
                residues = tuple((a[j] - a[i]) % p for i, j in arcs)
                counts["signed"] += 1
                yield {
                    "center": q,
                    "source": s,
                    "sink": t,
                    "arcs": arcs,
                    "potentials": a,
                    "residues": residues,
                }


def summarize(k, p, file=None):
    counts = collections.Counter()
    histograms = set()
    for result in cases(k, p, counts):
        histograms.add(tuple(sorted(result["residues"])))
        if file is not None:
            print(json.dumps(result, separators=(",", ":")), file=file)
    counts["histograms"] = len(histograms)
    counts["unrestricted"] = comb(k - 2, k - p)
    return dict(counts), sorted(histograms)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("p", nargs="*", type=int, default=[19, 17, 13])
    parser.add_argument("-k", type=int, default=23)
    parser.add_argument("--output-prefix", default=None)
    args = parser.parse_args()
    for prime in args.p:
        if args.output_prefix is not None:
            with open(f"{args.output_prefix}{args.k}-{prime}.jsonl", "w") as output:
                stats, patterns = summarize(args.k, prime, output)
        else:
            stats, patterns = summarize(args.k, prime)
        print(args.k, prime, stats, flush=True)
        if len(patterns) <= 20:
            print(*patterns, sep="\n", flush=True)
