"""Shape reductions for a hypothetical minimal weak tiling with k=23.
Pure Python. Run python3 sieve.py. See NOTES.md for the hypotheses.
"""

from bisect import bisect_left, bisect_right
from collections import defaultdict
from itertools import product
from math import factorial, prod

K = 23
PRIMES = (2, 3, 5, 7, 11, 13, 17, 19)


def vfact(n, p):
    """p-adic valuation of n!"""
    v = 0
    while n:
        n //= p
        v += n
    return v


def valuation(n, p):
    assert n > 0
    v = 0
    while n % p == 0:
        v += 1
        n //= p
    return v


def make(exponents):
    return prod(p**e for p, e in zip(PRIMES, exponents))


def divisors(exponents):
    return sorted(
        prod(values)
        for values in product(
            *[[p**a for a in range(e + 1)] for p, e in zip(PRIMES, exponents)]
        )
    )


def window(W, widths):
    """Strictly nonspanning widths in W/K < w < W."""
    return bisect_right(widths, W // K), bisect_left(widths, W)


def budget(n, p):
    return max(0, vfact(n, p) - (p == 2))


def axis_exps():
    return tuple(budget(K - 2, p) for p in PRIMES)


def area_exp(m, p):
    """Upper bound for primitive tile area exponent given width exponent m."""
    need = next(n for n in range(K - 1) if budget(n, p) >= m)
    return m + budget(min(K - 2, K - need), p)


def branch_data():
    by_area = defaultdict(list)
    rules = [
        [area_exp(m, p) for m in range(limit + 1)]
        for p, limit in zip(PRIMES, axis_exps())
    ]
    for exponents in product(*(range(len(row)) for row in rules)):
        area = tuple(row[e] for row, e in zip(rules, exponents))
        by_area[area].append(make(exponents))
    return by_area


def records(by_area):
    for exps, boards in by_area.items():
        widths = divisors(exps)
        for W in boards:
            a, b = window(W, widths)
            yield b - a, W, widths[-1]


def shapes(W):
    """Return a fixed-area board and a superset of allowed integer widths."""
    exps = tuple(valuation(W, p) for p in PRIMES)
    if make(exps) != W or any(m > u for m, u in zip(exps, axis_exps())):
        raise ValueError("W outside the oriented primitive domains")
    cap = tuple(area_exp(m, p) for m, p in zip(exps, PRIMES))
    widths = divisors(cap)
    a, b = window(W, widths)
    D = widths[-1]
    return W, K * D // W, D, widths[a:b]


def baseline():
    """Meet-in-the-middle count on the short square denominator grid."""
    f = tuple(vfact(K - 2, p) for p in PRIMES)
    F = K * make(f)
    sizes = tuple(2 * v for v in f)
    left = divisors(sizes[:2] + (0,) * 6)
    right = divisors((0, 0) + sizes[2:])
    count = 0
    for unit in (1, K):
        for a in left:
            w = a * unit
            count += bisect_right(right, (F - 1) // w) - bisect_right(
                right, F // (K * w)
            )
    return count


def main():
    n = baseline()
    print(f"Short-grid widths {n:,} before orientation, {n // 2:,} after")
    assert n == 713702
    by_area = branch_data()
    max_exp = tuple(map(max, zip(*by_area.keys())))
    cap = make(max_exp)
    assert cap == factorial(22) // 4
    print(f"Universal tile area {cap:,} = 22!/4")
    print(f"Universal width denominator {make(axis_exps()):,} = 21!/2")
    b = list(records(by_area))
    print(
        f"Width branches {len(b):,}, {sum(n >= K for n, w, d in b):,} with at least 23 options"
    )
    print(f"Area caps {len(by_area):,}")
    print(f"Mean widths per branch {sum(r[0] for r in b) / len(b):,.2f}")
    n, W, D = max(b)
    print(f"Maximum {n:,} at W = {W:,} and cap {D:,}")
    assert (len(b), n) == (57600, 15929)
    assert len(shapes(W)[3]) == n
    assert all(D % w == 0 and W // 23 < w < W for w in shapes(W)[3])
    print("Area exponents by p and primitive board-width exponent, starting at 0")
    for p, u in zip(PRIMES, axis_exps()):
        print(p, [area_exp(m, p) for m in range(u + 1)])


if __name__ == "__main__":
    main()
