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


def build(k, bits=5, universal=False, witness=None, *, cuts=None, boundary_cuts=None):
    """Construct a digit MILP, optional assignment and exact decoder.

    The witness consists of integer (x,y,width,height) tuples on the F-grid.
    Its orientation is canonicalized before assigning values. Supplying it
    does not change any model coefficient, bound or variable type. Optional
    cuts(k,F,B,pairs,var,row,exact) adds non-spanning constraints.
    boundary_cuts receives the same arguments followed by sides.
    """
    if universal and (cuts is not None or boundary_cuts is not None):
        raise ValueError("Non-spanning cuts require minimum mode")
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

    def constant(v):
        variables = num(v)
        for x, y in zip(variables, digits(v)):
            row([(x, 1)], y)
        return variables

    # Pick the orientation with the smaller minimum width. Reflect about
    # either axis until the narrowest tile's center is in the lower left.
    if witness is None:
        witness = [(0, 0, 0, 0)] * k
    if len(witness) != k:
        raise ValueError("Expected k witness rectangles")
    if min(p[2] for p in witness) > min(p[3] for p in witness):
        witness = [(y, x, h, w) for x, y, w, h in witness]
    witness = sorted(witness, key=lambda t: t[2])
    a, b, c, d = witness[0]
    if 2 * a + c > F:
        witness = [(F - x - w, y, w, h) for x, y, w, h in witness]
    if 2 * b + d > F:
        witness = [(x, F - y - h, w, h) for x, y, w, h in witness]

    # An edge is on the lower/left boundary when the start is 0, or on
    # the upper/right boundary when the end is F.
    zero = constant(0)
    lower = constant(F // k)
    layout = []
    pairs = []
    sides = [[] for _ in range(4)]
    for i, (a, b, c, d) in enumerate(witness):
        x, y, w, h = map(num, (a, b, c, d))
        if pairs:
            le(pairs[-1][0], w, 1)
            le(h, pairs[-1][1], 1)
        pairs.append((w, h))
        product(w, h)
        right = add(x, w)
        top = add(y, h)
        le(right, fixed)
        le(top, fixed)
        if not universal:
            le(w, fixed, 1)
            le(h, fixed, 1)
        layout.append((x, y, right, top))
        if not i:
            le(add(x, right), fixed)
            le(add(y, top), fixed)
        sides[0].append((borrow(x, zero, 1), h))
        sides[1].append((borrow(fixed, right, 1), h))
        sides[2].append((borrow(y, zero, 1), w))
        sides[3].append((borrow(fixed, top, 1), w))
    le(pairs[0][0], pairs[-1][1])
    le(lower, pairs[0][0], int(not universal))
    le(lower, pairs[-1][1], int(not universal))

    # Each side must have precisely length F. Linearize the incidence
    # of each tile with that side and propagate the base-B carries.
    for members in sides:
        row(
            [(on, 1) for on, length in members],
            1 if universal else 2,
            k if universal else max(2, 2 * (k + 1) // 3 - 1),
        )
        carry = None
        value = 0
        for i, d in enumerate(digits(F)):
            chosen = []
            for on, length in members:
                v = length[i]
                z = var(values[on] * values[v], B - 1, False)
                row([(z, 1), (on, 1 - B)], 1 - B, 0)
                row([(z, 1), (v, -1), (on, 1 - B)], 1 - B, 0)
                row([(z, 1), (v, -1)], 1 - B, 0)
                chosen.append((z, 1))
            value = (value + sum(values[z] for z, _ in chosen)) // B
            nxt = var(value, k - 1) if i + 1 < n else None
            row(chosen + [(carry, 1), (nxt, -B)], d)
            carry = nxt

    # Exactly one tile at each corner. All occurrence bits are binary.
    for side1 in sides[:2]:
        for side2 in sides[2:]:
            corners = []
            for (a, _), (b, _) in zip(side1, side2):
                v = var(values[a] * values[b], 1, False)
                row([(v, 1), (a, -1)], -1, 0)
                row([(v, 1), (b, -1)], -1, 0)
                row([(v, 1), (a, -1), (b, -1)], -1, 0)
                corners.append((v, 1))
            row(corners, 1)
    if cuts is not None:
        cuts(k, F, B, pairs, var, row, exact)
    if boundary_cuts is not None:
        boundary_cuts(k, F, B, pairs, var, row, exact, sides)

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
    p.add_argument(
        "--residue",
        action="store_true",
        help="Add the large-prime histograms in minimum mode",
    )
    p.add_argument(
        "--signed",
        action="store_true",
        help="Add signed large-prime histograms and wall incidence cuts",
    )
    args = p.parse_args()
    if args.signed and (args.universal or args.residue):
        p.error("--signed requires minimum mode and replaces --residue")
    if args.universal and args.residue:
        p.error("--residue requires the nonspanning minimum mode")
    if not args.universal and args.k <= 10:
        from support import supports

        result = supports(args.k)
        if not result["possible"]:
            print("Line presolve excluded", result)
            raise SystemExit(0)
    cuts = None
    if args.residue:
        from residue import add_cuts

        cuts = add_cuts
    wall_cuts = None
    if args.signed:
        from signed import add_cuts as wall_cuts
    model, _, decode = build(
        args.k, universal=args.universal, cuts=cuts, boundary_cuts=wall_cuts
    )
    A = model["constraints"].A
    print("k", args.k, "MILP rows,columns", A.shape, "nonzeros", A.nnz, flush=True)
    if args.seconds > 0:
        result = milp(**model, options={"time_limit": args.seconds})
        print(result.message)
        if result.x is not None:
            print(decode(result.x))
