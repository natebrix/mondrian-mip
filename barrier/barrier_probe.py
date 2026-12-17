"""Convex log-barrier diagnostics: real k=9 solution and rationality landscape probe.

Requires Python 3.10+ standard library only.
1. Constructs an explicit 9-tile real (irrational) equal-area dissection of the
   unit square with pairwise distinct widths via the strictly convex log-barrier
   E(x) = -sum_{(u,v) in E} ln(x_v - x_u), and checks disjointness and coverage.
2. Recovers the 24-tile benchmark seam potentials from its topology alone using
   the same convex barrier solver and verifies exact rational balance.
3. Probes all valid single-edge perturbations of that 24-tile seam graph to
   measure how many interior coordinates remain rational under local topology moves.
"""

import csv
import math
from collections import Counter
from fractions import Fraction
from itertools import combinations
from pathlib import Path


def solve_barrier(n, edges, weights=None, max_iter=40):
    """Minimize -sum w_e ln(x_v - x_u) with x_0 = 0 and x_{n-1} = 1."""
    if weights is None:
        weights = [1.0] * len(edges)
    indeg = [0] * n
    adj = [[] for _ in range(n)]
    for u, v in edges:
        if u == v:
            return None
        adj[u].append(v)
        indeg[v] += 1
    queue = [i for i in range(n) if indeg[i] == 0]
    order = []
    while queue:
        u = queue.pop()
        order.append(u)
        for v in adj[u]:
            indeg[v] -= 1
            if indeg[v] == 0:
                queue.append(v)
    if len(order) != n or order[0] != 0 or order[-1] != n - 1:
        return None
    in_c = [0] * n
    out_c = [0] * n
    for u, v in edges:
        out_c[u] += 1
        in_c[v] += 1
    if any(in_c[i] == 0 or out_c[i] == 0 for i in range(1, n - 1)):
        return None

    m = n - 2
    rank = {u: i for i, u in enumerate(order)}
    x = [rank[i] / (n - 1) for i in range(n)]
    x[0], x[n - 1] = 0.0, 1.0
    if any(x[v] <= x[u] for u, v in edges):
        return None
    if m == 0:
        return x

    def energy(xv):
        return -sum(w * math.log(xv[v] - xv[u]) for (u, v), w in zip(edges, weights))

    for _ in range(max_iter):
        g = [0.0] * m
        H = [[0.0] * m for _ in range(m)]
        for (u, v), w in zip(edges, weights):
            d = x[v] - x[u]
            inv = w / d
            c = inv / d
            if 0 < u < n - 1:
                g[u - 1] += inv
                H[u - 1][u - 1] += c
            if 0 < v < n - 1:
                g[v - 1] -= inv
                H[v - 1][v - 1] += c
            if 0 < u < n - 1 and 0 < v < n - 1:
                H[u - 1][v - 1] -= c
                H[v - 1][u - 1] -= c
        if max(abs(val) for val in g) < 1e-13:
            break
        # Solve SPD linear system H * dx = -g via Gaussian elimination with pivoting.
        A = [H[i] + [-g[i]] for i in range(m)]
        for i in range(m):
            piv = max(range(i, m), key=lambda r: abs(A[r][i]))
            A[i], A[piv] = A[piv], A[i]
            p = A[i][i]
            if abs(p) < 1e-18:
                return None
            for j in range(i, m + 1):
                A[i][j] /= p
            for r in range(m):
                if r != i and A[r][i] != 0.0:
                    f = A[r][i]
                    for j in range(i, m + 1):
                        A[r][j] -= f * A[i][j]
        dx = [0.0] + [A[i][m] for i in range(m)] + [0.0]
        e0 = energy(x)
        step = 1.0
        while step > 1e-12:
            xn = [x[i] + step * dx[i] for i in range(n)]
            if all(xn[v] > xn[u] + 1e-15 for u, v in edges) and energy(xn) <= e0 + 1e-12:
                x = xn
                break
            step *= 0.5
        else:
            break
    return x


def verify_real_9():
    """Verify an explicit 9-tile real equal-area distinct-width unit-square tiling."""
    n = 6
    edges = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 5), (2, 3), (2, 4), (3, 4), (4, 5)]
    x = solve_barrier(n, edges)
    if x is None:
        raise RuntimeError("Convex barrier failed on k=9 topology")
    max_grad = max(
        abs(
            sum(
                (1.0 / (x[v] - x[u]) if u == i else -1.0 / (x[v] - x[u]))
                for u, v in edges
                if i in (u, v)
            )
        )
        for i in range(1, n - 1)
    )
    widths = sorted(x[v] - x[u] for u, v in edges)
    min_gap = min(widths[i + 1] - widths[i] for i in range(len(widths) - 1))
    h = {(u, v): 1.0 / (9.0 * (x[v] - x[u])) for u, v in edges}

    y03 = (0.0, h[(0, 3)])
    y02 = (y03[1], y03[1] + h[(0, 2)])
    y01 = (y02[1], y02[1] + h[(0, 1)])
    y12 = (y02[1], y02[1] + h[(1, 2)])
    y15 = (y12[1], y12[1] + h[(1, 5)])
    y23 = (y03[1], y03[1] + h[(2, 3)])
    y24 = (y23[1], y23[1] + h[(2, 4)])
    y34 = (0.0, h[(3, 4)])
    y45 = (0.0, h[(4, 5)])
    rects = {
        (0, 3): (x[0], x[3], *y03),
        (0, 2): (x[0], x[2], *y02),
        (0, 1): (x[0], x[1], *y01),
        (1, 2): (x[1], x[2], *y12),
        (1, 5): (x[1], x[5], *y15),
        (2, 3): (x[2], x[3], *y23),
        (2, 4): (x[2], x[4], *y24),
        (3, 4): (x[3], x[4], *y34),
        (4, 5): (x[4], x[5], *y45),
    }
    seam_err = max(
        abs(y01[1] - 1.0),
        abs(y15[1] - 1.0),
        abs(y24[1] - y12[1]),
        abs(y34[1] - y23[1]),
        abs(y45[1] - y24[1]),
    )
    total_area = sum((b - a) * (d - c) for a, b, c, d in rects.values())
    for (a, b, c, d), (e, f, g, hh) in combinations(rects.values(), 2):
        if min(b, f) > max(a, e) + 1e-12 and min(d, hh) > max(c, g) + 1e-12:
            raise RuntimeError("Overlap in k=9 real tiling")
    if max_grad > 1e-12 or seam_err > 1e-12 or abs(total_area - 1.0) > 1e-12 or min_gap < 1e-3:
        raise RuntimeError("Precision or distinctness check failed on k=9 real tiling")
    print(
        f"k=9 real equal-area tiling: max_grad={max_grad:.2e}, seam_err={seam_err:.2e}, "
        f"min_width_gap={min_gap:.6f}, area={total_area:.15f}"
    )
    print("  x =", [round(v, 10) for v in x])


def probe_landscape(csv_path):
    """Recover the 24-tile potentials via convex barrier and probe 1-edge neighbors."""
    with Path(csv_path).open(encoding="utf-8") as f:
        tiles = [
            tuple(int(r[field]) for field in ("x", "y", "width", "height"))
            for r in csv.DictReader(f)
        ]
    xs = sorted({t for x, y, w, h in tiles for t in (x, x + w)})
    n = len(xs)
    edges = sorted((xs.index(x), xs.index(x + w)) for x, y, w, h in tiles)
    xstar = solve_barrier(n, edges)
    if xstar is None:
        raise RuntimeError("Convex barrier failed on 24-tile graph")

    # Verify exact rational recovery against the CSV seam coordinates.
    W = xs[-1]
    recovered = [Fraction(v).limit_denominator(100000) for v in xstar]
    expected = [Fraction(v, W) for v in xs]
    if recovered != expected:
        raise RuntimeError("Recovered potentials do not match exact rational benchmark")
    max_err = max(abs(xstar[i] - float(recovered[i])) for i in range(n))
    dens = [f.denominator for f in recovered[1:-1]]
    print(
        f"k=24 exact recovery: n={n}, max_err={max_err:.2e}, "
        f"lcm={math.lcm(*dens)}, interior_dens={dens}"
    )

    # Probe all valid single-edge endpoint mutations that keep a simple bipolar DAG.
    edge_set = set(edges)
    counts = Counter()
    best_err = 1.0
    tested = 0
    for idx, (u, v) in enumerate(edges):
        candidates = [(u, v2) for v2 in range(u + 1, n) if v2 != v] + [
            (u2, v) for u2 in range(0, v) if u2 != u
        ]
        for nu, nv in candidates:
            if (nu, nv) in edge_set:
                continue
            ne = edges[:idx] + [(nu, nv)] + edges[idx + 1 :]
            x2 = solve_barrier(n, ne)
            if x2 is None:
                continue
            tested += 1
            n_rat = sum(
                abs(val - float(Fraction(val).limit_denominator(5000))) < 1e-11
                for val in x2[1:-1]
            )
            counts[n_rat] += 1
            err = max(
                abs(val - float(Fraction(val).limit_denominator(10000)))
                for val in x2[1:-1]
            )
            if err < best_err:
                best_err = err
    print(
        f"k=24 1-edge neighbor probe: tested={tested}, "
        f"rational_coords_hist={sorted(counts.items())}, best_max_err(Q<=10000)={best_err:.2e}"
    )
    if tested == 0 or counts[n - 2] != 0:
        raise RuntimeError("Unexpected neighbor probe result")


def main():
    verify_real_9()
    probe_landscape(Path(__file__).resolve().parents[1] / "examples" / "solution.csv")
    print("PASS")


if __name__ == "__main__":
    main()
