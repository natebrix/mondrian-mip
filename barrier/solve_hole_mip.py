"""Solve harvested exact rational macro-floorplan holes by sparse 0-1 MILP.

Requires Python 3.10+, NumPy, and SciPy >= 1.9. Pipe JSON lines from either
harvest_macro (integer weights) or harvest_rat_weights (rational hole weights):
    ./harvest_macro --mode general --min-k 24 --max-k 36 | python3 solve_hole_mip.py
    ./harvest_macro --mode small   --min-k 24 --max-k 34 | python3 solve_hole_mip.py --peel
    ./harvest_rat_weights --q-max 4 --min-k 24 --max-k 26 \\
      | python3 solve_hole_mip.py --peel --two-arms --workers 4 --max-norm-lcm 200 --limit 300

Reconstructs exact 2D room rectangles from the planar face embedding, primal
potentials, and exact rational room areas w_e / q, extracts connected multi-room
holes, optionally peels alternating unit-area strips from free corners of hole arms,
ranks deduplicated holes by normalized coordinate LCM, and solves each hole with a
generalized 5-nonzero signed-corner cancellation MILP in both orientations.
"""

import argparse
import csv
import json
import multiprocessing as mp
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


def dual_rects(n, faces, edges, weights, qf, q=1):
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
        h = F(w, q) / (qf[v] - qf[u])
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
    if max(y) != F(sum(weights), q):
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


def peel_one_arm(hole, fixed, idx, cur_r, min_r, max_den=600):
    """Peel alternating V/H unit-area strips from free corners of hole[idx]."""
    a, b, c, d = hole[idx]
    if (c - a) * (d - b) <= 1:
        return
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
    used0 = {r[2] - r[0] for r in fixed}
    for hs, vs in corners:
        for start_v in (True, False):
            ca, cb, cc, cd = a, b, c, d
            cur_used = set(used0)
            peeled = list(fixed)
            r_now = cur_r
            step = 0
            while (cc - ca) * (cd - cb) > 1 and r_now > min_r:
                do_v = (step % 2 == 0) == start_v
                step += 1
                if do_v:
                    w = F(1, 1) / (cd - cb)
                    if w in cur_used or w >= cc - ca or (max_den and w.denominator > max_den):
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
                    if w in cur_used or h >= cd - cb or (max_den and h.denominator > max_den):
                        break
                    if vs == "T":
                        tile = (ca, cd - h, cc, cd)
                        cd = cd - h
                    else:
                        tile = (ca, cb, cc, cb + h)
                        cb = cb + h
                if max_den and max(ca.denominator, cb.denominator, cc.denominator, cd.denominator) > max_den:
                    break
                cur_used.add(tile[2] - tile[0])
                peeled.append(tile)
                r_now -= 1
                nhole = others + [(ca, cb, cc, cd)]
                if is_connected(nhole):
                    yield nhole, list(peeled), r_now


def peel_arm_variants(hole, fixed, min_r, max_r, two_arms=False, max_den=600):
    """Peel alternating H/V unit-area strips from free corners of hole arms."""
    total_r_f = sum((c - a) * (d - b) for a, b, c, d in hole)
    if total_r_f.denominator != 1:
        return
    total_r = int(total_r_f)
    if min_r <= total_r <= max_r:
        yield hole, fixed, total_r
    areas = sorted(
        [((c - a) * (d - b), i) for i, (a, b, c, d) in enumerate(hole)],
        reverse=True,
    )
    for arm_area, idx in areas[:2]:
        if arm_area <= 1:
            continue
        for nhole, nfixed, nr in peel_one_arm(
            hole, fixed, idx, total_r, min_r, max_den=max_den
        ):
            if min_r <= nr <= max_r:
                yield nhole, nfixed, nr
            elif two_arms and max_r < nr <= max_r + 5:
                rem_areas = sorted(
                    [((c - a) * (d - b), j) for j, (a, b, c, d) in enumerate(nhole[:-1])],
                    reverse=True,
                )
                if rem_areas and rem_areas[0][0] > 1:
                    for nh2, nf2, nr2 in peel_one_arm(
                        nhole, nfixed, rem_areas[0][1], nr, min_r, max_den=max_den
                    ):
                        if min_r <= nr2 <= max_r:
                            yield nh2, nf2, nr2


def best_norm_anchor(hole_rects):
    """Pick y_anchor among hole y-levels minimizing normalized hole coordinate LCM."""
    xmin = min(r[0] for r in hole_rects)
    xmax = max(r[2] for r in hole_rects)
    W = xmax - xmin
    raw_ys = sorted({v for a, b, c, d in hole_rects for v in (b, d)})
    best = None
    for y_anchor in raw_ys:
        norm_hole = [
            ((a - xmin) / W, (b - y_anchor) * W, (c - xmin) / W, (d - y_anchor) * W)
            for a, b, c, d in hole_rects
        ]
        xs = {v for a, b, c, d in norm_hole for v in (a, c)}
        ys = {v for a, b, c, d in norm_hole for v in (b, d)}
        lx = lcm(*(v.denominator for v in xs))
        ly = lcm(*(v.denominator for v in ys))
        key = (lcm(lx, ly), max(lx, ly))
        if best is None or key < best[0]:
            best = (key, xmin, W, y_anchor, norm_hole)
    return best


def canon_hole_key(k, hole_rects, fixed_widths):
    """Canonical signature modulo horizontal and vertical board reflections."""
    fw = tuple(sorted(fixed_widths))
    sigs = []
    for fx in (False, True):
        for fy in (False, True):
            pts = []
            for a, b, c, d in hole_rects:
                na, nc = (1 - c, 1 - a) if fx else (a, c)
                nb, nd = (k - d, k - b) if fy else (b, d)
                pts.append((na, nb, nc, nd))
            sigs.append(tuple(sorted(pts)))
    return (k, min(sigs), fw)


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
    """5-nonzero signed-corner cancellation MILP on a Farey grid anchored optimally."""
    _, xmin, W, y_anchor, norm_hole = best_norm_anchor(hole_rects)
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


def _solve_pair(task):
    meta, nhole, nfixed, nr, dx, dy, max_cols, seconds = task
    fw = [c - a for a, b, c, d in nfixed]
    fh = [d - b for a, b, c, d in nfixed]
    chosen, nc1 = solve_hole_one_orient(nhole, fw, nr, dx, dy, max_cols, seconds)
    if chosen is not None:
        return (meta, nfixed + chosen, nc1, 0, False)
    nhole_t = [(b, a, d, c) for a, b, c, d in nhole]
    chosen_t, nc2 = solve_hole_one_orient(nhole_t, fh, nr, dx, dy, max_cols, seconds)
    if chosen_t is not None:
        chosen = [(b, a, d, c) for a, b, c, d in chosen_t]
        return (meta, nfixed + chosen, nc1, nc2, True)
    return (meta, None, nc1, nc2, False)


def _save_csv(path, P):
    with path.open("w", newline="", encoding="utf-8") as out:
        writer = csv.writer(out)
        writer.writerow(["id", "x", "y", "width", "height"])
        for i, (a, b, c, d) in enumerate(P, 1):
            writer.writerow([i, a, b, c - a, d - b])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", type=Path, help="Read JSONL from file instead of stdin")
    p.add_argument("--dx", type=int, default=11)
    p.add_argument("--dy", type=int, default=5)
    p.add_argument("--min-r", type=int, default=7)
    p.add_argument("--max-r", type=int, default=14)
    p.add_argument("--max-cols", type=int, default=25000)
    p.add_argument("--seconds", type=float, default=1.0)
    p.add_argument("--peel", action="store_true", help="Peel alternating outer arm strips")
    p.add_argument("--two-arms", action="store_true", help="Allow sequential 2-arm peeling")
    p.add_argument("--max-raw-lcm", type=int, default=0, help="Filter input macro LCM (0 = off)")
    p.add_argument("--max-peel-den", type=int, default=600, help="Denominator bound while peeling")
    p.add_argument("--max-norm-lcm", type=int, default=0, help="Filter normalized hole LCM (0 = off)")
    p.add_argument("--workers", type=int, default=1, help="Parallel worker processes")
    p.add_argument("--limit", type=int, default=0, help="Stop after N unique holes (0 = all)")
    p.add_argument("--csv", type=Path, help="Save a verified solution if found")
    args = p.parse_args()

    t0 = time.perf_counter()
    seen_raw = set()
    seen = set()
    candidates = []
    recs_read = 0

    stream = args.input.open(encoding="utf-8") if args.input else sys.stdin
    try:
        for line in stream:
            if not line.strip():
                continue
            recs_read += 1
            rec = json.loads(line)
            if args.max_raw_lcm and rec.get("lcm", 0) > args.max_raw_lcm:
                continue
            M, n, k = rec["M"], rec["n"], rec["k"]
            q = rec.get("q", 1)
            edges = [tuple(e) for e in rec["edges"]]
            faces = rec["faces"]
            w = rec["w"]
            qf = [F(s) for s in rec["x"]]
            rects = dual_rects(n, faces, edges, w, qf, q=q)
            if rects is None:
                continue
            if "hole_idx" in rec:
                hset = set(rec["hole_idx"])
            else:
                hset = {i for i in range(M) if w[i] != q}
            fixed = [rects[i] for i in range(M) if i not in hset]
            hole = [rects[i] for i in range(M) if i in hset]
            if not is_connected(hole):
                continue
            raw_key = canon_hole_key(k, hole, [c - a for a, b, c, d in fixed])
            if raw_key in seen_raw:
                continue
            seen_raw.add(raw_key)

            if args.peel:
                variants = peel_arm_variants(
                    hole,
                    fixed,
                    args.min_r,
                    args.max_r,
                    two_arms=args.two_arms,
                    max_den=args.max_peel_den,
                )
            else:
                total_r_f = sum((c - a) * (d - b) for a, b, c, d in hole)
                variants = (
                    [(hole, fixed, int(total_r_f))]
                    if total_r_f.denominator == 1
                    else []
                )

            for nhole, nfixed, nr in variants:
                if not (args.min_r <= nr <= args.max_r):
                    continue
                fw = [c - a for a, b, c, d in nfixed]
                key = canon_hole_key(k, nhole, fw)
                if key in seen:
                    continue
                seen.add(key)
                b1 = best_norm_anchor(nhole)[0][0]
                b2 = best_norm_anchor([(b, a, d, c) for a, b, c, d in nhole])[0][0]
                score = min(b1, b2)
                if args.max_norm_lcm and score > args.max_norm_lcm:
                    continue
                meta = (str(rec.get("name", M)), M, k, q, nr, score)
                candidates.append((score, nr, k, meta, nhole, nfixed, nr))
    finally:
        if args.input:
            stream.close()

    candidates.sort(key=lambda t: (t[0], t[1], t[2]))
    if args.limit and len(candidates) > args.limit:
        candidates = candidates[: args.limit]

    print(
        f"Prepared {recs_read} macros -> {len(seen)} unique holes -> "
        f"solving {len(candidates)} on {args.workers} worker(s) "
        f"(prep {time.perf_counter() - t0:.2f} s)",
        flush=True,
    )
    if not candidates:
        return

    tasks = [
        (c[3], c[4], c[5], c[6], args.dx, args.dy, args.max_cols, args.seconds)
        for c in candidates
    ]

    holes_tested = 0
    mips_run = 0

    def handle(res):
        nonlocal holes_tested, mips_run
        meta, tiles, nc1, nc2, transp = res
        name, M, k, q, nr, score = meta
        holes_tested += 1
        mips_run += 1 if (tiles is not None and not transp) else 2
        if tiles is not None:
            W, H, P = verify_and_scale(k, tiles)
            print(
                f"FOUND {k} pieces on {W} x {H} (macro={name}, q={q}, r={nr}, "
                f"nlcm={score}, cols=({nc1},{nc2}), transposed={transp})",
                flush=True,
            )
            if args.csv:
                _save_csv(args.csv, P)
            return True
        if holes_tested <= 25 or holes_tested % 25 == 0 or holes_tested == len(tasks):
            print(
                f"#{holes_tested:3d} {name:12s} k={k:2d} q={q} r={nr:2d} nlcm={score:3d} "
                f"cols=({nc1:5d},{nc2:5d}) infeasible",
                flush=True,
            )
        return False

    if args.workers <= 1:
        for task in tasks:
            if handle(_solve_pair(task)):
                return
    else:
        with mp.Pool(processes=args.workers) as pool:
            for res in pool.imap_unordered(_solve_pair, tasks):
                if handle(res):
                    pool.terminate()
                    return

    print(
        f"Done: {holes_tested} unique holes ({mips_run} MILPs) in "
        f"{time.perf_counter() - t0:.2f} s"
    )


if __name__ == "__main__":
    main()
