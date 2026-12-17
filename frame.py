"""Construct a strictly rectangular perfect Mondrian tiling by sparse 0-1 MILP.

Run with Python 3.10+ and SciPy 1.9+. Example:
    python frame.py --max-k 24 --csv result.csv

The six-rectangle outer pattern and alternating edge strips are motivated by
https://github.com/FreemanSlaughter/perfect-mondrian-rectangle .
No outer dimensions, coordinates, or tile sizes are read. Each candidate
frame has a three-band remainder, solved on a bounded rational grid.
The resulting minimum is *only* within the searched family and grid.
"""

import argparse
import csv
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, count
from math import lcm

from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


def frames(k):
    """Yield six fixed-area exterior tiles, p additional strips and a hole.
    The temporary board is 1 x k with y increasing downwards. d is bottom
    depth and A is the area of the upper band right of the first tile.
    """
    for d in range(2, k - 2):
        s = k - d
        left = F(1, s)
        bottom = F(1, d)
        for A in range(1, s - 1):
            t = A / (1 - left)
            u = left + 1 / (s - t)
            if u >= bottom:
                continue
            v = s - 1 / (bottom - u)
            if v <= t:
                continue
            z = bottom + 1 / (k - v)
            q = u + 1 / (v - t)
            if not z < q < 1:
                continue
            fixed = [
                (0, 0, left, s),
                (0, s, bottom, k),
                (left, t, u, s),
                (u, v, bottom, s),
                (bottom, v, z, k),
                (u, t, q, v),
            ]
            if len({r - l for l, _, r, _ in fixed}) != len(fixed):
                continue
            x, y = left, F(0)
            for p in range(A):
                if x > z:
                    break  # search only holes with widest band first
                bands = [(x, y, t), (q, t, v), (z, v, k)]  # (left, top, bottom)
                yield (k, d, A, p), bands, fixed.copy()
                if p % 2 == 0:
                    tile = x, y, x + 1 / (t - y), t
                    x = tile[2]
                else:
                    tile = x, y, 1, y + 1 / (1 - x)
                    y = tile[3]
                if tile[2] - tile[0] in {r - l for l, _, r, _ in fixed}:
                    break
                fixed.append(tile)


def complete(bands, fixed, dx, dy):
    """Enumerate unit-area placements. Each column has four signed corners
    and one width incidence. Double prefix sums recover exact cell coverage.
    Distinct widths suffice here because the final axis scales are free.
    """
    L, _, T = bands[0]
    W = 1 - L
    hole = [((l - 1) / W, (a - T) * W, (b - T) * W) for l, a, b in bands]
    X = {F(-i, j) for j in range(1, dx + 1) for i in range(j + 1)}
    Y = {
        F(i, j)
        for j in range(1, dy + 1)
        for i in range(int(hole[0][1] * j), int(hole[-1][2] * j) + 1)
    }
    rhs = Counter()
    for l, a, b in hole:
        X.add(l)
        Y.update([a, b])
        rhs[l, a] += 1
        rhs[0, b] += 1
        rhs[l, b] -= 1
        rhs[0, a] -= 1
    avoid = {(r - l) / W for l, _, r, _ in fixed}
    pairs = defaultdict(list)
    for b, d in combinations(sorted(Y), 2):
        if d - b < 1:
            continue
        bound = max(l for l, t, u in hole if b < u and d > t)
        w = 1 / (d - b)
        if w <= -bound and w not in avoid:
            pairs[w].append((b, d, bound))
    placements = [
        (a, b, c, d)
        for a, c in combinations(sorted(X), 2)
        for b, d, limit in pairs.get(c - a, ())
        if a >= limit
    ]
    if not placements:
        return None, 0
    corners = {p: i for i, p in enumerate(rhs)}
    groups = {}
    rows, cols, data = [], [], []
    for j, (a, b, c, d) in enumerate(placements):
        for point, val in [((a, b), 1), ((c, d), 1), ((a, d), -1), ((c, b), -1)]:
            rows.append(corners.setdefault(point, len(corners)))
            cols.append(j)
            data.append(val)
        groups.setdefault(c - a, []).append(j)
    low = [rhs[p] for p in corners]
    high = low.copy()
    for choices in groups.values():
        rows.extend([len(low)] * len(choices))
        cols.extend(choices)
        data.extend([1] * len(choices))
        low.append(0)
        high.append(1)
    n = len(placements)
    M = coo_matrix((data, (rows, cols)), shape=(len(low), n)).tocsc()
    sol = milp(
        [0.0] * n,
        integrality=1,
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(M, low, high),
    )
    if sol.status == 2:
        return None, n
    if not sol.success:
        raise RuntimeError(sol.message)
    chosen = [
        (1 + a * W, T + b / W, 1 + c * W, T + d / W)
        for (a, b, c, d), f in zip(placements, sol.x)
        if f > 0.5
    ]
    return fixed + chosen, n


def integer_solution(k, tiles):
    """Minimize the product of integer axis multipliers within this pattern."""
    sw = lcm(*(F(x).denominator for r in tiles for x in r[::2]))
    sh = lcm(*(F(y).denominator for r in tiles for y in r[1::2]))
    if len(tiles) != k or len({c - a for a, b, c, d in tiles}) != k:
        raise ValueError("Bad count or repeated width")
    for mult in count(1):
        for i in range(1, mult + 1):
            if mult % i:
                continue
            sx, sy = sw * i, sh * (mult // i)
            if sx == k * sy:
                continue
            P = [
                (int(a * sx), int(b * sy), int(c * sx), int(d * sy))
                for a, b, c, d in tiles
            ]
            if len({u for a, b, c, d in P for u in [c - a, d - b]}) != 2 * k:
                continue
            check(k, sx, k * sy, P)
            return sx, k * sy, sorted(P, key=lambda r: (r[1], r[0]))


def check(k, W, H, P):
    """Check integer coordinates, exact coverage, strictness and rotations."""
    if W == H or len(P) != k:
        raise ValueError("Square canvas or wrong tile count")
    shapes = set()
    for a, b, c, d in P:
        w, h = c - a, d - b
        if not (0 <= a < c <= W and 0 <= b < d <= H and w != h and k * w * h == W * H):
            raise ValueError("Invalid tile")
        shapes.add(tuple(sorted((w, h))))
    if len(shapes) != k:
        raise ValueError("Congruent pair")
    for (a, b, c, d), (e, f, g, h) in combinations(P, 2):
        if not (c <= e or g <= a or d <= f or h <= b):
            raise ValueError("Overlap")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-k", type=int, default=24)
    parser.add_argument("--dx", type=int, default=11)
    parser.add_argument("--dy", type=int, default=5)
    parser.add_argument("--csv")
    args = parser.parse_args()
    tested = 0
    for k in range(2, args.max_k + 1):
        before = tested
        for params, bands, fixed in frames(k):
            tested += 1
            P, n = complete(bands, fixed, args.dx, args.dy)
            if P is None:
                continue
            W, H, tiles = integer_solution(k, P)
            print(f"Frame {tested}  (k,d,A,p)={params}  columns={n}")
            print(f"Fixed {len(fixed)}  selected {len(P) - len(fixed)}")
            print(f"Verified {W} x {H}  count={k}  tile area={W * H // k}")
            if args.csv:
                with open(args.csv, "w", newline="") as out:
                    writer = csv.writer(out)
                    writer.writerow(["id", "x", "y", "width", "height"])
                    for i, (a, b, c, d) in enumerate(tiles, 1):
                        writer.writerow([i, a, b, c - a, d - b])
            return
        print(
            f"k={k}  no solution among {tested - before} generated frames", flush=True
        )
    print("No solution in the chosen family and grids.")


if __name__ == "__main__":
    main()
