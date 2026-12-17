"""Finite all-denominators MILP for the FIRST width-distinct tiling.
Use SciPy >= 1.9. The full instances are research models. Check witnesses
with integers, and do not use floating-point infeasibility as a formal proof.
From k to k+1 the no-spanning assumption is valid only if all smaller k
have been excluded. Pass universal=True to permit nonminimal patterns.
"""

from itertools import combinations
from math import factorial

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


def build(k, bits=5, universal=False, witness=None):
    assert k >= 2 and 1 <= bits <= 10
    F = factorial(k) if universal else k * factorial(k - 2)
    M = F * F // k
    B = 2**bits
    n = (F.bit_length() + bits - 1) // bits
    lb, ub, integral, values = [], [], [], []
    rows, cols, vals, L, U = [], [], [], [], []

    def var(v, hi=1, integer=True):
        lb.append(0)
        ub.append(hi)
        integral.append(integer)
        values.append(v)
        return len(lb) - 1

    def row(terms, lo, hi=None):
        for j, d in terms:
            if j is not None:
                rows.append(len(L))
                cols.append(j)
                vals.append(d)
        L.append(lo)
        U.append(lo if hi is None else hi)

    def digits(x, count=n):
        return [(x // B**i) % B for i in range(count)]

    def num(x):
        return [var(v, B - 1) for v in digits(x)]

    def exact(x):
        return sum(values[i] * B**j for j, i in enumerate(x))

    fixed = num(F)
    for x, v in zip(fixed, digits(F)):
        row([(x, 1)], v)

    # a+b=c. Leave no overflow in the top digit.
    def add(a, b):
        c = num(exact(a) + exact(b))
        carry = None
        value = 0
        for i in range(n):
            value = (values[a[i]] + values[b[i]] + value) // B
            nxt = var(value) if i + 1 < n else None
            row([(a[i], 1), (b[i], 1), (carry, 1), (c[i], -1), (nxt, -B)], 0)
            carry = nxt
        return c

    # Return the final borrow, equal to 1 iff a-b-strict<0.
    def borrow(a, b, strict=0):
        carry = None
        value = strict
        for i in range(n):
            value = int(values[a[i]] - values[b[i]] - value < 0)
            nxt = var(value)
            start = strict if i == 0 else 0
            row([(a[i], 1), (b[i], -1), (carry, -1), (nxt, B)], start, B - 1 + start)
            carry = nxt
        return carry

    def le(a, b, strict=0):
        row([(borrow(b, a, strict), 1)], 0)

    def product(w, h):
        # Split each width limb into bits. Linearize bit * height limb.
        buckets = [[] for _ in range(2 * n)]
        for i, a in enumerate(w):
            weighted = []
            for bit in range(bits):
                u = var((values[a] >> bit) & 1)
                weighted.append((u, 2**bit))
                for j, b in enumerate(h):
                    z = var(values[u] * values[b], B - 1, False)
                    row([(z, 1), (u, 1 - B)], 1 - B, 0)
                    row([(z, 1), (b, -1), (u, 1 - B)], 1 - B, 0)
                    row([(z, 1), (b, -1)], 1 - B, 0)
                    buckets[i + j].append((z, 2**bit))
            row(weighted + [(a, -1)], 0)
        carry = None
        value = 0
        for i, d in enumerate(digits(M, 2 * n)):
            value = (value + sum(values[j] * a for j, a in buckets[i])) // B
            nxt = var(value, n * (B - 1)) if i + 1 < 2 * n else None
            row(buckets[i] + [(carry, 1), (nxt, -B)], d)
            carry = nxt

    if witness is None:
        witness = [(0, 0, 0, 0)] * k
    assert len(witness) == k
    layout = []
    previous = None
    for x, y, w, h in sorted(witness, key=lambda t: t[2]):
        x, y, w, h = map(num, (x, y, w, h))
        if previous is not None:
            le(previous, w, 1)
        previous = w
        product(w, h)
        right = add(x, w)
        top = add(y, h)
        le(right, fixed)
        le(top, fixed)
        if not universal:
            le(w, fixed, 1)
            le(h, fixed, 1)
        layout.append((x, y, right, top))
    for (a, b, c, d), (e, f, g, h) in combinations(layout, 2):
        failures = [borrow(e, c), borrow(a, g), borrow(f, d), borrow(b, h)]
        row([(v, 1) for v in failures], 0, 3)
    A = coo_matrix((vals, (rows, cols)), shape=(len(L), len(lb))).tocsc()
    cons = LinearConstraint(A, L, U)

    def decode(solution):
        def read(num):
            return sum(round(float(solution[j])) * B**i for i, j in enumerate(num))

        rects = [tuple(map(read, p)) for p in layout]
        assert all(
            0 <= a < c <= F and 0 <= b < d <= F and (c - a) * (d - b) == M
            for a, b, c, d in rects
        )
        assert len({c - a for a, b, c, d in rects}) == k
        assert all(
            c <= e or a >= g or d <= f or b >= h
            for (a, b, c, d), (e, f, g, h) in combinations(rects, 2)
        )
        return rects

    model = {
        "c": np.zeros(len(lb)),
        "integrality": integral,
        "bounds": Bounds(lb, ub),
        "constraints": cons,
    }
    return model, np.array(values, dtype=np.int64), decode


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("k", type=int)
    p.add_argument("--seconds", type=float, default=0.0)
    p.add_argument("--universal", action="store_true")
    args = p.parse_args()
    model, _, decode = build(args.k, universal=args.universal)
    A = model["constraints"].A
    print("k", args.k, "MILP rows,columns", A.shape, "nonzeros", A.nnz, flush=True)
    if args.seconds > 0:
        result = milp(**model, options={"time_limit": args.seconds})
        print(result.message)
        if result.x is not None:
            print(decode(result.x))
