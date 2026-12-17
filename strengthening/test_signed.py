"""Independent labeled brute force through six exceptions and MILP row checks."""

from itertools import combinations, permutations, product
from math import factorial

from signed import add_cuts, signatures


def ordered(q, s, t, arcs, pos):
    if any(i < q and j < q and pos[i] >= pos[j] for i, j in arcs):
        return False
    into = [pos[i] for i, j in arcs if j == q]
    out = [pos[j] for i, j in arcs if i == q]
    if s < q and min(into, default=q) >= min(out, default=q):
        return False
    return not (t < q and max(out, default=-1) <= max(into, default=-1))


def brute(k, p):
    """Tiny reference implementation. No symmetry or propagation pruning."""
    b = k - p + 1
    assert b <= 7
    result = set()
    for q in range(1, (2 * b - 3) // 3 + 1):
        pairs = list(combinations(range(q), 2))
        for bits in product(range(2), repeat=len(pairs)):
            simple = [pair for pair, bit in zip(pairs, bits) if bit]
            for counts in product(range(b + 1), repeat=q):
                if sum(counts) + len(simple) != b:
                    continue
                e = simple + [(i, q) for i, c in enumerate(counts) for _ in range(c)]
                if any(
                    sum(((mask >> i) ^ (mask >> j)) & 1 for i, j in e) < 3
                    for mask in range(1, 1 << q)
                ):
                    continue
                for marked in set(e):
                    s, t = marked
                    edges = e.copy()
                    edges.remove(marked)
                    free = sorted(set(range(q + 1)) - {s, t})
                    for vals in product(range(p), repeat=len(free)):
                        a = {s: 0, t: 1, **dict(zip(free, vals))}
                        if any(a[i] == a[j] for i, j in edges):
                            continue
                        current = [0] * (q + 1)
                        current[s], current[t] = k, -k
                        for i, j in edges:
                            flow = pow(a[i] - a[j], -1, p)
                            current[i] += flow
                            current[j] -= flow
                        if any(c % p for c in current):
                            continue
                        for reverse in product((False, True), repeat=len(edges)):
                            arcs = [
                                (j, i) if rev else (i, j)
                                for (i, j), rev in zip(edges, reverse)
                            ]
                            starts, stops = map(set, zip(*arcs))
                            if starts - {q} != set(range(q)) - {t}:
                                continue
                            if stops - {q} != set(range(q)) - {s}:
                                continue
                            if not any(
                                ordered(q, s, t, arcs, pos)
                                for pos in permutations(range(q))
                            ):
                                continue
                            r = [(a[j] - a[i]) % p for i, j in arcs]
                            walls = [
                                tuple(
                                    sorted(x for edge, x in zip(arcs, r) if v in edge)
                                )
                                for v in (s, t)
                                if v < q
                            ]
                            walls.sort(key=lambda wall: (len(wall), wall))
                            if len(walls) == 1:
                                walls.append(())
                            result.add((tuple(sorted(r)), *walls))
    return tuple(sorted(result))


def check_synthetic(k, p, signature, axis, reverse, walls=True):
    """Exercise active cases on synthetic digits, independent of geometry."""
    F, B = k * factorial(k - 2), 32
    values = []

    def var(v, hi=1, integer=True):
        assert 0 <= v <= hi and (not integer or v == int(v))
        values.append(v)
        return len(values) - 1

    def row(terms, lo, hi=None):
        u = sum(values[j] * d for j, d in terms)
        assert lo <= u <= (lo if hi is None else hi), (lo, u, hi)

    def exact(digits):
        return sum(values[z] * B**j for j, z in enumerate(digits))

    def number(n):
        return [var(n // B**t % B, B - 1) for t in range(3)]

    pairs = []
    if signature is None:
        units, first, second = [1] * k, (), ()
    else:
        units, first, second = signature
    for r in units:
        d = p * (F // p * r % p)
        h = p * (F // p * pow(k * r, -1, p) % p)
        a, b = number(d), number(h)
        pairs.append((a, b) if axis == 0 else (b, a))
    while len(pairs) < k:
        a, b = number(p * p), number(1)
        pairs.append((a, b) if axis == 0 else (b, a))
    members = [[0] * k for _ in range(4)]
    used = set()
    for slot, wall in enumerate((first, second)):
        for x in wall:
            j = next(j for j, r in enumerate(units) if x == r and j not in used)
            used.add(j)
            members[2 * axis + (reverse ^ slot)][j] = 1
    sides = [[(var(x), None) for x in m] for m in members] if walls else None
    add_cuts(k, F, B, pairs, var, row, exact, sides, primes=[p])


def compare_unsigned():
    from collections import Counter
    from math import prod

    from residue import histograms

    for p in (13, 17, 19):
        previous = set(histograms(23, p))
        signed = {t[0] for t in signatures(23, p)}
        projected = set()
        for hist in signed:
            counts = Counter(min(x, p - x) for x in hist)
            projected.add(tuple(counts[r] for r in range(1, (p + 1) // 2)))
        assert projected <= previous
        before = sum(prod(n + 1 for n in h) for h in previous)
        print(
            p,
            "unsigned",
            len(previous),
            "to",
            len(projected),
            "signed",
            before,
            "to",
            len(signed),
        )


def check_reference(path):
    import csv

    import numpy as np
    from strong import build

    with open(path) as f:
        rects = [
            tuple(int(r[x]) for x in ("x", "y", "width", "height"))
            for r in csv.DictReader(f)
        ]
    k = len(rects)
    assert k == 24
    W = max(x + w for x, y, w, h in rects)
    H = max(y + h for x, y, w, h in rects)
    F = k * factorial(k - 2)

    def scale(n, d):
        assert n * F % d == 0
        return n * F // d

    witness = [
        (scale(x, W), scale(y, H), scale(w, W), scale(h, H)) for x, y, w, h in rects
    ]
    model, values, decode = build(k, witness=witness, boundary_cuts=add_cuts)
    bounds = model["bounds"]
    assert (values >= bounds.lb).all() and (values <= bounds.ub).all()
    cons = model["constraints"]
    A = cons.A.astype(np.int64)
    assert (cons.A.data == A.data).all()
    y = A @ values
    assert (cons.lb <= y).all() and (y <= cons.ub).all()
    assert len(decode(values)) == 24
    print("24-piece witness verified", A.shape, A.nnz)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--reference", help="CSV for the optional integrated 24-piece check"
    )
    parser.add_argument(
        "--compare", action="store_true", help="compare residue.py tables"
    )
    args = parser.parse_args()
    for k, p in (
        (7, 5),
        (8, 5),
        (9, 5),
        (12, 7),
        (16, 11),
        (17, 11),
        (23, 19),
        (23, 17),
    ):
        table = signatures(k, p)
        assert table == brute(k, p), (k, p)
        print("brute check", k, p, len(table), flush=True)
    for p, sizes in (
        (19, (4, 3, 3, 4)),
        (17, (21, 7, 8, 22)),
        (13, (3109, 72, 189, 3993)),
    ):
        table = signatures(23, p)
        assert (
            len({t[0] for t in table}),
            len({t[1] for t in table}),
            len({t[1:] for t in table}),
            len(table),
        ) == sizes
        print("table", p, sizes, flush=True)
    for p in (19, 17):
        table = signatures(23, p)
        for i, s in enumerate(table):
            check_synthetic(23, p, s, i % 2, (i // 2) % 2)
        check_synthetic(23, p, None, 0, 0)
        check_synthetic(23, p, table[-1], 1, 1, walls=False)
    print("active and absent prime assignment checks passed", flush=True)
    if args.compare:
        compare_unsigned()
    if args.reference:
        check_reference(args.reference)
