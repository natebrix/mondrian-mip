"""Solve harvested exact rational macro-floorplan holes by sparse 0-1 MILP.

Requires Python 3.10+, NumPy, and SciPy >= 1.9. Pipe JSON lines from harvest_macro:
    ./harvest_macro --mode general --min-k 24 --max-k 36 | python solve_hole_mip.py
    ./harvest_macro --mode small   --min-k 24 --max-k 34 | python solve_hole_mip.py --peel

Reconstructs exact 2D room rectangles from the planar face embedding and primal
potentials, extracts connected multi-room holes, optionally peels alternating
outer strips from free corners of hole arms, and solves each hole with a
generalized 5-nonzero signed-corner cancellation MILP in both orientations.
"""

import argparse
import csv
import json
import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, count
from math import lcm
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


def dual_rects(n, faces, edges, weights, qf):
    """Recover exact 2D rectangles on the 1 x k board from primal potentials and faces."""
    left_face = {}
    for fi, f in enumerate(faces):
        L = len(f)
        for i in range(L):
            left_face[(f[i], f[(i + 1) % L])] = fi
    bot_f = left_face.get((0, 1))
    top_f = left_face.get((1, 0))
    if bot_f is None or top_f is None:
        return None
    dual_adj = [[] for _ in range(len(faces))]
    edge_faces = []
    for (u, v), w in zip(edges, weights):
        if qf[u] > qf[v]:
            u, v = v, u
        if qf[u] == qf[v]:
            return None
        f_l = left_face.get((u, v))
        f_r = left_face.get((v, u))
        if f_l is None or f_r is None:
            return None
        h = F(w, 1) / (qf[v] - qf[u])
        dual_adj[f_r].append((f_l, h))
        dual_adj[f_l].append((f_r, -h))
        edge_faces.append((u, v, f_r, f_l, h))
    y = [None] * len(faces)
    y[bot_f] = F(0)
    stack = [bot_f]
    while stack:
        f = stack.pop()
        for nf, dh in dual_adj[f]:
            if y[nf] is None:
                y[nf] = y[f] + dh
                stack.append(nf)
            elif y[nf] != y[f] + dh:
                return None
    if any(val is None for val in y):
        return None
    if y[top_f] < 0:
        y = [-val for val in y]
    ymin = min(y)
    y = [val - ymin for val in y]
    if max(y) != sum(weights):
        return None
    rects = []
    for u, v, f_r, f_l, h in edge_faces:
        y0, y1 = (y[f_r], y[f_l]) if y[f_r] < y[f_l] else (y[f_l], y[f_r])
        if y1 - y0 != h:
            return None
        rects.append((qf[u], y0, qf[v], y1))
    return rects


def touching(r1, r2):
    a, b, c, d = r1
    e, f, g, h = r2
    if (c == e or g == a) and min(d, h) > max(b, f):
        return True
    if (d == f or h == b) and min(c, g) > max(a, e):
        return True
    return False


def is_connected(hole):
    if not hole:
        return False
    vis = {0}
    stack = [0]
    while stack:
        u = stack.pop()
        for v in range(len(hole)):
            if v not in vis and touching(hole[u], hole[v]):
                vis.add(v)
                stack.append(v)
    return len(vis) == len(hole)


def peel_arm_variants(hole, fixed, min_r, max_r):
    """Peel alternating H/V unit-area strips from free corners of hole arms."""
    total_r = int(sum((c - a) * (d - b) for a, b, c, d in hole))
    used0 = {c - a for a, b, c, d in fixed}
    if min_r <= total_r <= max_r:
        yield hole, fixed, total_r
    areas = [(int((c - a) * (d - b)), i) for i, (a, b, c, d) in enumerate(hole)]
    areas.sort(reverse=True)
    for arm_area, idx in areas[:2]:
        if arm_area < 3:
            continue
        a, b, c, d = hole[idx]
        others = [hole[j] for j in range(len(hole)) if j != idx]
        free_l = not any(r[2] == a and min(r[3], d) > max(r[1], b) for r in others)
        free_r = not any(r[0] == c and min(r[3], d) > max(r[1], b) for r in others)
        free_b = not any(r[3] == b and min(r[2], c) > max(r[0], a) for r in others)
        free_t = not any(r[1] == d and min(r[2], c) > max(r[0], a) for r in others)
        corners = []
        if free_l and free_t:
            corners.append(("L", "T"))
        if free_l and free_b:
            corners.append(("L", "B"))
        if free_r and free_t:
            corners.append(("R", "T"))
        if free_r and free_b:
            corners.append(("R", "B"))
        for hs, vs in corners:
            for start_v in (True, False):
                ca, cb, cc, cd = a, b, c, d
                cur_used = set(used0)
                peeled = list(fixed)
                cur_r = total_r
                for step in range(arm_area - 1):
                    do_v = (step % 2 == 0) == start_v
                    if do_v:
                        w = F(1, 1) / (cd - cb)
                        if w in cur_used or w >= cc - ca:
                            break
                        if hs == "L":
                            tile = (ca, cb, ca + w, cd)
                            ca = ca + w
                        else:
                            tile = (cc - w, cb, cc, cd)
                            cc = cc - w
                    else:
                        w = cc - ca
                        h = F(1, 1) / w
                        if w in cur_used or h >= cd - cb:
                            break
                        if vs == "T":
                            tile = (ca, cd - h, cc, cd)
                            cd = cd - h
                        else:
                            tile = (ca, cb, cc, cb + h)
                            cb = cb + h
                    cur_used.add(tile[2] - tile[0])
                    peeled.append(tile)
                    cur_r -= 1
                    if min_r <= cur_r <= max_r:
                        nhole = others + [(ca, cb, cc, cd)]
                        if is_connected(nhole):
                            yield nhole, list(peeled), cur_r


def rect_inside_hole(a, b, c, d, hole_rects, xs, ys):
    for i in range(len(xs) - 1):
        if xs[i + 1] <= a or xs[i] >= c:
            continue
        mx = (xs[i] + xs[i + 1]) / 2
        for j in range(len(ys) - 1):
            if ys[j + 1] <= b or ys[j] >= d:
                continue
            my = (ys[j] + ys[j + 1]) / 2
            if not any(
                ra <= mx <= rc and rb <= my <= rd for ra, rb, rc, rd in hole_rects
            ):
                return False
    return True


def solve_hole_one_orient(
    hole_rects, fixed_widths, r_tiles, dx=11, dy=5, max_cols=25000, time_limit=1.0
):
    """5-nonzero signed-corner cancellation MILP on a Farey grid anchored at an internal step."""
    xmin = min(r[0] for r in hole_rects)
    xmax = max(r[2] for r in hole_rects)
    ymin = min(r[1] for r in hole_rects)
    W = xmax - xmin
    raw_ys = sorted({v for a, b, c, d in hole_rects for v in (b, d)})
    y_anchor = raw_ys[1] if len(raw_ys) >= 3 else ymin
    norm_hole = [
        ((a - xmin) / W, (b - y_anchor) * W, (c - xmin) / W, (d - y_anchor) * W)
        for a, b, c, d in hole_rects
    ]
    h_xs = sorted({v for a, b, c, d in norm_hole for v in (a, c)})
    h_ys = sorted({v for a, b, c, d in norm_hole for v in (b, d)})
    y_lo, y_hi = h_ys[0], h_ys[-1]

    X = set(h_xs) | {F(i, j) for j in range(1, dx + 1) for i in range(j + 1)}
    Y = set(h_ys)
    for j in range(1, dy + 1):
        for i in range(int(y_lo * j) - 1, int(y_hi * j) + 2):
            v = F(i, j)
            if y_lo <= v <= y_hi:
                Y.add(v)

    rhs = Counter()
    for a, b, c, d in norm_hole:
        rhs[(a, b)] += 1
        rhs[(c, d)] += 1
        rhs[(a, d)] -= 1
        rhs[(c, b)] -= 1
    rhs = Counter({p: v for p, v in rhs.items() if v != 0})

    avoid = {w / W for w in fixed_widths}
    x_diffs = defaultdict(list)
    for a, c in combinations(sorted(X), 2):
        w = c - a
        if w not in avoid:
            x_diffs[w].append((a, c))

    placements = []
    for b, d in combinations(sorted(Y), 2):
        w = F(1, 1) / (d - b)
        if w not in x_diffs:
            continue
        for a, c in x_diffs[w]:
            if rect_inside_hole(a, b, c, d, norm_hole, h_xs, h_ys):
                placements.append((a, b, c, d))

    if len(placements) < r_tiles or len(placements) > max_cols:
        return None, len(placements)

    corners = {p: i for i, p in enumerate(rhs)}
    groups = defaultdict(list)
    rows, cols, data = [], [], []
    for j, (a, b, c, d) in enumerate(placements):
        for pt, val in [((a, b), 1), ((c, d), 1), ((a, d), -1), ((c, b), -1)]:
            rows.append(corners.setdefault(pt, len(corners)))
            cols.append(j)
            data.append(val)
        groups[c - a].append(j)

    low = [rhs.get(p, 0) for p in corners]
    high = low.copy()
    for choices in groups.values():
        ri = len(low)
        rows.extend([ri] * len(choices))
        cols.extend(choices)
        data.extend([1] * len(choices))
        low.append(0)
        high.append(1)
    n = len(placements)
    rows.extend([len(low)] * n)
    cols.extend(range(n))
    data.extend([1] * n)
    low.append(r_tiles)
    high.append(r_tiles)

    M = coo_matrix((data, (rows, cols)), shape=(len(low), n)).tocsc()
    sol = milp(
        np.zeros(n),
        integrality=1,
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(M, low, high),
        options={"time_limit": time_limit},
    )
    if sol.status != 0 or sol.x is None:
        return None, n
    chosen = [
        (xmin + a * W, y_anchor + b / W, xmin + c * W, y_anchor + d / W)
        for (a, b, c, d), val in zip(placements, sol.x)
        if val > 0.5
    ]
    return chosen, n


def verify_and_scale(k, tiles):
    """Exact integer verification and minimal strict nonsquare axis scaling."""
    if len(tiles) != k or len({r[2] - r[0] for r in tiles}) != k:
        raise ValueError("Wrong tile count or repeated width")
    for a, b, c, d in tiles:
        if not (0 <= a < c <= 1 and 0 <= b < d <= k and (c - a) * (d - b) == 1):
            raise ValueError("Invalid tile geometry or area")
    for (a, b, c, d), (e, f, g, h) in combinations(tiles, 2):
        if not (c <= e or g <= a or d <= f or h <= b):
            raise ValueError("Tile overlap")
    sw = lcm(*(x.denominator for r in tiles for x in (r[0], r[2])))
    sh = lcm(*(y.denominator for r in tiles for y in (r[1], r[3])))
    for prod in count(1):
        for sx_m in range(1, prod + 1):
            if prod % sx_m:
                continue
            sy_m = prod // sx_m
            sx, sy = sw * sx_m, sh * sy_m
            W, H = sx, k * sy
            if W == H:
                continue
            P = [
                (int(a * sx), int(b * sy), int(c * sx), int(d * sy))
                for a, b, c, d in tiles
            ]
            if len({s for a, b, c, d in P for s in (c - a, d - b)}) == 2 * k:
                return W, H, sorted(P, key=lambda r: (r[1], r[0]))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dx", type=int, default=11)
    p.add_argument("--dy", type=int, default=5)
    p.add_argument("--min-r", type=int, default=7)
    p.add_argument("--max-r", type=int, default=14)
    p.add_argument("--max-cols", type=int, default=25000)
    p.add_argument("--seconds", type=float, default=1.0)
    p.add_argument("--peel", action="store_true", help="Peel alternating outer arm strips")
    p.add_argument("--limit", type=int, default=0, help="Stop after N unique holes (0 = all)")
    p.add_argument("--csv", type=Path, help="Save a verified solution if found")
    args = p.parse_args()

    t0 = time.perf_counter()
    seen = set()
    holes_tested = 0
    mips_run = 0

    for line in sys.stdin:
        if not line.strip():
            continue
        rec = json.loads(line)
        M, n, k = rec["M"], rec["n"], rec["k"]
        edges = [tuple(e) for e in rec["edges"]]
        faces = rec["faces"]
        w = rec["w"]
        qf = [F(s) for s in rec["x"]]
        rects = dual_rects(n, faces, edges, w, qf)
        if rects is None:
            continue
        fixed = [rects[i] for i in range(M) if w[i] == 1]
        hole = [rects[i] for i in range(M) if w[i] > 1]
        if not is_connected(hole):
            continue

        variants = (
            peel_arm_variants(hole, fixed, args.min_r, args.max_r)
            if args.peel
            else [(hole, fixed, sum(w[i] for i in range(M) if w[i] > 1))]
        )
        for nhole, nfixed, nr in variants:
            if not (args.min_r <= nr <= args.max_r):
                continue
            sig = (k, tuple(sorted(nhole)))
            if sig in seen:
                continue
            seen.add(sig)
            holes_tested += 1
            fw = [c - a for a, b, c, d in nfixed]
            fh = [d - b for a, b, c, d in nfixed]
            chosen, nc1 = solve_hole_one_orient(
                nhole, fw, nr, args.dx, args.dy, args.max_cols, args.seconds
            )
            mips_run += 1
            if chosen is not None:
                W, H, P = verify_and_scale(k, nfixed + chosen)
                print(
                    f"FOUND {k} pieces on {W} x {H} (macro={rec.get('name', M)}, r={nr}, cols={nc1})"
                )
                if args.csv:
                    with args.csv.open("w", newline="", encoding="utf-8") as out:
                        writer = csv.writer(out)
                        writer.writerow(["id", "x", "y", "width", "height"])
                        for i, (a, b, c, d) in enumerate(P, 1):
                            writer.writerow([i, a, b, c - a, d - b])
                return
            nhole_t = [(b, a, d, c) for a, b, c, d in nhole]
            chosen_t, nc2 = solve_hole_one_orient(
                nhole_t, fh, nr, args.dx, args.dy, args.max_cols, args.seconds
            )
            mips_run += 1
            if chosen_t is not None:
                chosen = [(b, a, d, c) for a, b, c, d in chosen_t]
                W, H, P = verify_and_scale(k, nfixed + chosen)
                print(
                    f"FOUND {k} pieces on {W} x {H} (macro={rec.get('name', M)}, r={nr}, cols={nc2}, transposed)"
                )
                if args.csv:
                    with args.csv.open("w", newline="", encoding="utf-8") as out:
                        writer = csv.writer(out)
                        writer.writerow(["id", "x", "y", "width", "height"])
                        for i, (a, b, c, d) in enumerate(P, 1):
                            writer.writerow([i, a, b, c - a, d - b])
                return
            print(
                f"#{holes_tested:3d} {rec.get('name', M):10s} k={k:2d} r={nr:2d} "
                f"cols=({nc1:5d},{nc2:5d}) infeasible",
                flush=True,
            )
            if args.limit and holes_tested >= args.limit:
                print(
                    f"Done: {holes_tested} unique holes ({mips_run} MILPs) in "
                    f"{time.perf_counter() - t0:.2f} s"
                )
                return
    print(
        f"Done: {holes_tested} unique holes ({mips_run} MILPs) in "
        f"{time.perf_counter() - t0:.2f} s"
    )


if __name__ == "__main__":
    main()
