"""Find strictly rectangular equal-area Mondrian tilings by a projection MILP.

Requires Python 3.10+ and scipy>=1.9. Run 'python search.py --help'.
Input consists of search bounds. No drawing, board dimensions or tile sizes
are read. This is a restricted search. See README.md for the restrictions
and complete.py for a separate unrestricted formulation.
"""

import argparse
import csv
import json
import time
from collections import defaultdict
from dataclasses import asdict, dataclass
from itertools import combinations, count, pairwise
from math import factorial, gcd, lcm
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


@dataclass(frozen=True)
class Limits:
    max_v: int = 300
    width_factor: int = 4
    cut_factor: int = 2
    degree: int = 4


def instances(k, limits):
    """Generate v in the search family. The temporary height is k*v."""
    f = factorial(k // 2)
    return [
        v for v in range(1, min(f, limits.max_v) + 1) if gcd(k, v) == 1 and f % v == 0
    ]


def catalog(k, v, limits):
    """Enumerate normalized widths p/q in (1,k), keeping integral heights.

    Base unit D clears all denominators in x. We use a board kD by kv,
    so width D*p/q has height kv*q/p. The right edge of a projected
    interval is exclusive. Construct coordinates before allocating a MIP.
    """
    H = k * v
    f = factorial(k // 2)
    den = [
        q
        for q in range(1, k * limits.width_factor + 1)
        if gcd(q, v) == 1 and f % q == 0
    ]
    D = lcm(*den)
    W = k * D
    widths = {}
    X = {0, W}
    numerators = [p for p in range(2, H + 1) if H % p == 0]
    for q in den:
        for p in numerators:
            if q < p < k * q and gcd(p, q) == 1:
                w = (D // q) * p
                widths[w] = (H // p) * q
                if q <= limits.cut_factor * k:
                    X.update((w, W - w))
    return W, H, widths, X


def balanced(incoming, outgoing, height, H, degree):
    """Enumerate seam configurations by matching sums of tile heights."""
    if not incoming or not outgoing:
        return

    def subsets(arcs, n):
        for group in combinations(arcs, n):
            total = sum(height[e] for e in group)
            if total <= H:
                yield total, group

    # Incoming and outgoing sets are separately width-distinct by construction.
    for ni in range(1, min(len(incoming), degree - 1) + 1):
        by_total = defaultdict(list)
        for total, group in subsets(incoming, ni):
            by_total[total].append(group)
        for no in range(1, min(len(outgoing), degree - ni) + 1):
            if ni + no < 3:  # One in and one out would have equal widths.
                continue
            for total, b in subsets(outgoing, no):
                for a in by_total.get(total, ()):
                    if len({y - x for x, y in a + b}) == ni + no:
                        yield a + b


def configurations(W, H, dims, X, limits):
    """Generate the possible sets of incident intervals at each used cut."""
    L, R, height = defaultdict(list), defaultdict(list), {}
    for x in sorted(X):
        for w, h in sorted(dims.items()):
            if x + w in X:
                e = (x, x + w)
                L[x + w].append(e)
                R[x].append(e)
                height[e] = h
    # At x=0 allow any subset of outgoing intervals summing to H.
    # Each source column represents one interval, with no degree cap.
    source = [(e,) for e in R[0]]
    if not source:
        return {}
    S = {0: source}
    for x in sorted(X - {0, W}):
        opts = list(balanced(L[x], R[x], height, H, limits.degree))
        if opts:
            S[x] = opts
    # An internal interval must occur in some configuration at both ends.
    while 0 in S:
        starts, ends = set(), set()
        for x, groups in S.items():
            for group in groups:
                for edge in group:
                    (starts if edge[0] == x else ends).add(edge)
        good = {e for e in starts if e[1] == W or e in ends}
        if starts == good and ends <= good:
            return S
        C = {}
        for x, groups in S.items():
            opts = [g for g in groups if all(e in good for e in g)]
            if opts:
                C[x] = opts
        S = C
    return {}


def pack(W, H, dims, arcs):
    """Exact subproblem. Fill the leftmost gap at the first unfinished y.

    A tile covering this gap must start at its left and top edges. Every
    compressed column it spans must have the same fill depth. Try every
    such unused tile, so returning None certifies this projection cannot pack.
    """
    xs = sorted({x for e in arcs for x in e})
    if not xs or xs[0] != 0 or xs[-1] != W:
        return None
    index = {x: i for i, x in enumerate(xs)}
    options = defaultdict(list)
    for j, (a, b) in enumerate(arcs):
        options[index[a]].append((index[b], dims[b - a], 1 << j))
    depth = [0] * (len(xs) - 1)
    result = []

    def place(unused):
        if not unused:
            return min(depth) == max(depth) == H
        y = min(depth)
        i = depth.index(y)
        for j, h, bit in options[i]:
            if unused & bit and y + h <= H and all(c == y for c in depth[i:j]):
                depth[i:j] = [y + h] * (j - i)
                result.append((xs[i], y, xs[j] - xs[i], h))
                if place(unused ^ bit):
                    return True
                result.pop()
                depth[i:j] = [y] * (j - i)
        return False

    return result if place((1 << len(arcs)) - 1) else None


def verify(W, H, tiles, strict=True):
    """Independent integer checks, including coverage on every induced cell."""
    k = len(tiles)
    if k < 2 or (strict and W == H):
        raise ValueError("Invalid tile count or board")
    if len({w for x, y, w, h in tiles}) != k:
        raise ValueError("Repeated width")
    for x, y, w, h in tiles:
        if not all(type(v) is int for v in (x, y, w, h, W, H)):
            raise ValueError("Noninteger coordinates")
        if not (w > 0 and h > 0 and 0 <= x <= W - w and 0 <= y <= H - h):
            raise ValueError("Outside board")
        if k * w * h != W * H or (strict and w == h):
            raise ValueError("Invalid area or square")
    if strict and len({tuple(sorted((w, h))) for x, y, w, h in tiles}) != k:
        raise ValueError("Congruent tiles")
    for (x, y, w, h), (u, v, p, q) in combinations(tiles, 2):
        if x + w > u and u + p > x and y + h > v and v + q > y:
            raise ValueError("Overlap")
    X = sorted({0, W} | {t for x, y, w, h in tiles for t in (x, x + w)})
    Y = sorted({0, H} | {t for x, y, w, h in tiles for t in (y, y + h)})
    for a, b in pairwise(X):
        for c, d in pairwise(Y):
            if (
                sum(x <= a < b <= x + w and y <= c < d <= y + h for x, y, w, h in tiles)
                != 1
            ):
                raise ValueError("Coverage failure")
    return {"pairs": k * (k - 1) // 2, "cells": (len(X) - 1) * (len(Y) - 1)}


def strictify(W, H, tiles):
    """Choose the least product of integer axis scales for this affine layout."""
    verify(W, H, tiles, False)
    gx = gcd(W, *(z for x, y, w, h in tiles for z in (x, w)))
    gy = gcd(H, *(z for x, y, w, h in tiles for z in (y, h)))
    w0, h0 = W // gx, H // gy
    for product in count(1):
        for sx in range(1, product + 1):
            if product % sx:
                continue
            sy = product // sx
            w, h = w0 * sx, h0 * sy
            pieces = [
                (a // gx * sx, b // gy * sy, c // gx * sx, d // gy * sy)
                for a, b, c, d in tiles
            ]
            if w == h or len({s for x, y, c, d in pieces for s in (c, d)}) != 2 * len(
                tiles
            ):
                continue
            checks = verify(w, h, pieces)
            return {
                "width": w,
                "height": h,
                "area": w * h // len(tiles),
                "primitive": [w0, h0],
                "scales": [sx, sy],
                "tiles": pieces,
                "verified": checks,
            }


def solve_mip(W, H, k, dims, S, stats):
    """Choose configurations by MILP. Cut out any unstackable projection."""
    columns = [(x, c) for x, groups in S.items() for c in groups]
    nodes, edges, lengths = defaultdict(list), defaultdict(list), defaultdict(list)
    number = []
    for j, (x, group) in enumerate(columns):
        nodes[x].append((j, 1))
        for e in group:
            if e[1] < W:
                edges[e].append((j, 1 if x == e[0] else -1))
            if e[0] == x:
                lengths[e[1] - x].append((j, 1))
                number.append((j, 1))
    I, J, V, lo, hi = [], [], [], [], []

    def row(terms, lower, upper):
        I.extend([len(lo)] * len(terms))
        for j, val in terms:
            J.append(j)
            V.append(val)
        lo.append(lower)
        hi.append(upper)

    for x, terms in nodes.items():
        if x == 0:
            source_terms = [(j, dims[columns[j][1][0][1]]) for j, _ in terms]
            row(source_terms, H, H)
        else:
            row(terms, 0, 1)
    for terms in edges.values():
        row(terms, 0, 0)
    for terms in lengths.values():
        row(terms, 0, 1)
    row(number, k, k)
    while True:
        mat = coo_matrix(
            (V, (I, J)), shape=(len(lo), len(columns)), dtype=float
        ).tocsc()
        stats.update(binaries=len(columns), rows=len(lo), nonzeros=int(mat.nnz))
        answer = milp(
            np.zeros(len(columns)),
            integrality=1,
            bounds=Bounds(0, 1),
            constraints=LinearConstraint(mat, lo, hi),
        )
        stats["mip_calls"] += 1
        if answer.status == 2:
            return None
        if not answer.success:
            raise RuntimeError(answer.message)
        selected = [j for j, z in enumerate(answer.x) if z > 0.5]
        arcs = sorted(
            e for j in selected for e in columns[j][1] if e[0] == columns[j][0]
        )
        if len(arcs) != k or len({b - a for a, b in arcs}) != k:
            raise ArithmeticError("Invalid MILP incumbent")
        tiles = pack(W, H, dims, arcs)
        if tiles is not None:
            return strictify(W, H, tiles)
        # A distinct solution must omit at least one chosen configuration.
        # All selected groups start at least one tile and the total is k.
        row([(j, 1) for j in selected], 0, len(selected) - 1)
        stats["rejected"] += 1


def solve_instance(k, v, limits, audit=False):
    W, H, dims, X = catalog(k, v, limits)
    stat = {
        "k": k,
        "v": v,
        "widths": len(dims),
        "positions": len(X),
        "mip_calls": 0,
        "binaries": 0,
        "rows": 0,
        "nonzeros": 0,
        "rejected": 0,
    }
    if len(dims) < k:
        stat["status"] = "too few widths"
        return stat, None
    S = configurations(W, H, dims, X, limits)
    if not S:
        stat["status"] = "no supported start"
        return stat, None
    result = solve_mip(W, H, k, dims, S, stat)
    stat["status"] = "verified" if result else "infeasible in family"
    if audit:
        from audit import traverse

        exists, stat["audit_nodes"] = traverse(W, H, k, dims, S, pack)
        if exists != (result is not None):
            raise ArithmeticError("MILP and exact audit disagree")
    return stat, result


def search(first=2, last=24, limits=Limits(), audit=False, on_row=None):
    records = []
    for k in range(first, last + 1):
        for v in instances(k, limits):
            stats, result = solve_instance(k, v, limits, audit)
            records.append(stats)
            if on_row:
                on_row(stats)
            if result:
                return records, result
    return records, None


def write_csv(path, tiles):
    with Path(path).open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["id", "x", "y", "width", "height"])
        for i, tile in enumerate(tiles, 1):
            writer.writerow([i, *tile])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--min-k", type=int, default=2)
    p.add_argument("--max-k", type=int, default=24)
    p.add_argument("--max-v", type=int, default=300)
    p.add_argument("--width-factor", type=int, default=4)
    p.add_argument("--cut-factor", type=int, default=2)
    p.add_argument("--degree", type=int, default=4)
    p.add_argument(
        "--audit", action="store_true", help="cross-check the MIP by exact traversal"
    )
    p.add_argument("--csv", type=Path, help="save the first verified tiling")
    p.add_argument("--json", type=Path, help="save the search log and result")
    args = p.parse_args()
    if not (
        2 <= args.min_k <= args.max_k
        and args.degree >= 3
        and min(args.max_v, args.width_factor, args.cut_factor) > 0
    ):
        p.error("Invalid search bounds")
    limits = Limits(args.max_v, args.width_factor, args.cut_factor, args.degree)
    start = time.perf_counter()
    last = None

    def show(row):
        nonlocal last
        if row["k"] != last:
            last = row["k"]
            print(f"Checking {last} pieces", flush=True)

    records, result = search(args.min_k, args.max_k, limits, args.audit, show)
    secs = time.perf_counter() - start
    print(
        f"{len(records)} parameter pairs, {sum(r['mip_calls'] for r in records)} MILP calls in {secs:.3f} s"
    )
    if result:
        print(records[-1])
        print({key: val for key, val in result.items() if key != "tiles"})
        if args.csv:
            write_csv(args.csv, result["tiles"])
    else:
        print("No tiling found in this family within the supplied bounds.")
    if args.json:
        args.json.write_text(
            json.dumps(
                {
                    "limits": asdict(limits),
                    "audit": args.audit,
                    "records": records,
                    "result": result,
                },
                indent=2,
            ),
            encoding="utf-8",
        )


if __name__ == "__main__":
    main()
