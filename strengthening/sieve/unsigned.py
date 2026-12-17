"""Split the 23-piece width branches using the small residual graphs at 19 and 11."""

from collections import defaultdict
from itertools import product

from sieve import branch_data, divisors, shapes, window


def signed(a, p):
    return min(a % p, (-a) % p)


def tags(w, p):
    # The valuation (capped at two) and the unit part, modulo sign.
    if w % p:
        return (0, signed(w, p))
    if w % (p * p):
        return (1, signed(w // p, p))
    return (2, 0)


def keys(W):
    """Yield restrictions for each subcase at 19 and 11."""
    m, d = tags(W, 19)
    cases = []
    if not m:
        cases.append(("absent", [(0, c) for c in range(1, 10)]))
    for name, R in [("cycle", [5]), ("central", [9]), ("outer", [5, 4, 2])]:
        all_marked = [(1 - m, c) for c in range(1, 10)]
        if m:
            residual = [(1, signed(d * r, 19)) for r in R]
        else:
            residual = [(0, signed(d * pow(23 * r, -1, 19), 19)) for r in R]
        cases.append((name, all_marked + residual))
    a, u = tags(W, 11)
    ones = [(0, c) for c in range(1, 6)]
    twos = [(1, c) for c in range(1, 6)]
    sub = [("single", ones + twos)]
    if a:
        sub.append(("both", ones + [(2, 0), (1, u)]))
    for (label, V), (name, U) in product(cases, sub):
        yield label, name, V, U


def candidates(W):
    _, _H, _D, ws = shapes(W)
    for label, name, V, U in keys(W):
        yield label, name, [w for w in ws if tags(w, 19) in V and tags(w, 11) in U]


def counts():
    for area, boards in branch_data().items():
        table = defaultdict(list)
        for w in divisors(area):
            table[tags(w, 19), tags(w, 11)].append(w)
        for W in boards:
            # A copy of a branch with a superset of widths is harmless.
            for label, name, V, U in keys(W):
                n = 0
                for v in V:
                    for u in U:
                        a, b = window(W, table[v, u])
                        n += b - a
                yield n, W, label, name


def main():
    n = total = 0
    best = (0, 0, "", "")
    for row in counts():
        n += 1
        total += row[0]
        best = max(best, row)
    print("Branches", n, "mean", round(total / n, 2), "largest", best)
    count, W, l, s = best
    assert count == next(len(P) for a, b, P in candidates(W) if (a, b) == (l, s))


if __name__ == "__main__":
    main()
