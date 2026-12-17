"""Blind divisor-rich seam-configuration MILP search for perfect Mondrian partitions.

Requires Python 3.10+, NumPy, and SciPy >= 1.9. Run 'python blind_search.py --help'.
No drawing, board size, target piece count, smoothness bound, or parameter table
(such as v | (k//2)!, cut_factor, or width_factor) is supplied.

Method:
  1. Sieve exact divisor counts tau(A) over all positive integers 1..limit and rank
     candidate tile areas purely by descending tau(A) (ascending A on ties).
  2. Sweep piece counts k upward from --min-k to --max-k (default 19..28).
  3. Test canonical W | A boards (so H = k * (A // W), matching the 1 x k rational
     normalization) within --max-aspect.
  4. Include all valid divisor widths w | A in (W/k, W) and all depth-1 wall seams
     X1 = {0, W} U {w, W - w}, build exact balanced degree-<=4 seam configurations,
     prune unsupported arcs to a fixed point, and solve the 0-1 MILP with lazy
     exact 2D packing cuts (search.pack) and strict verification (search.strictify).
"""

import argparse
import json
import multiprocessing as mp
import time
from collections import defaultdict
from math import isqrt
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

from search import pack, strictify, write_csv


def top_tau_integers(limit, count):
    """Exact sieve for tau(n) across 1..limit; return top `count` by (-tau(n), n)."""
    if limit < 1 or count < 1:
        return []
    count = min(count, limit)
    tau = np.zeros(limit + 1, dtype=np.int32)
    for d in range(1, limit + 1):
        tau[d::d] += 1
    kth = int(np.partition(tau[1:], -count)[-count])
    cands = np.flatnonzero(tau[1:] >= kth) + 1
    pairs = sorted(((int(tau[a]), int(a)) for a in cands), key=lambda p: (-p[0], p[1]))
    return [(a, t) for t, a in pairs[:count]]


def divisors(n):
    small, large = [], []
    for d in range(1, isqrt(n) + 1):
        if n % d == 0:
            small.append(d)
            if d * d != n:
                large.append(n // d)
    return small + large[::-1]


def balanced_deg4(inc_wh, out_wh, H):
    """Enumerate balanced degree-<=4 seam configurations (1-2, 2-1, 1-3, 3-1, 2-2).

    At a fixed x, incoming widths are pairwise distinct and outgoing widths are
    pairwise distinct, so distinctness across the seam only requires disjointness
    between incoming and outgoing width sets.
    """
    if not inc_wh or not out_wh:
        return
    in1 = defaultdict(list)
    for w, h in inc_wh:
        if h <= H:
            in1[h].append(w)

    in2 = defaultdict(list)
    n_in = len(inc_wh)
    for i in range(n_in):
        w1, h1 = inc_wh[i]
        for j in range(i + 1, n_in):
            s = h1 + inc_wh[j][1]
            if s <= H:
                in2[s].append((w1, inc_wh[j][0]))

    out1 = defaultdict(list)
    for w, h in out_wh:
        if h <= H:
            out1[h].append(w)

    for s, ows in out1.items():
        if s in in2:
            for iw1, iw2 in in2[s]:
                for ow in ows:
                    if ow != iw1 and ow != iw2:
                        yield (iw1, iw2), (ow,)

    n_out = len(out_wh)
    for i in range(n_out):
        ow1, oh1 = out_wh[i]
        for j in range(i + 1, n_out):
            s = oh1 + out_wh[j][1]
            if s > H:
                continue
            ow2 = out_wh[j][0]
            if s in in1:
                for iw in in1[s]:
                    if iw != ow1 and iw != ow2:
                        yield (iw,), (ow1, ow2)
            if s in in2:
                for iw1, iw2 in in2[s]:
                    if iw1 != ow1 and iw1 != ow2 and iw2 != ow1 and iw2 != ow2:
                        yield (iw1, iw2), (ow1, ow2)

    if out1:
        max_out1 = max(out1)
        for i in range(n_in):
            w1, h1 = inc_wh[i]
            if h1 >= max_out1:
                continue
            for j in range(i + 1, n_in):
                h12 = h1 + inc_wh[j][1]
                if h12 >= max_out1:
                    continue
                w2 = inc_wh[j][0]
                for idx in range(j + 1, n_in):
                    s = h12 + inc_wh[idx][1]
                    if s in out1:
                        w3 = inc_wh[idx][0]
                        for ow in out1[s]:
                            if ow != w1 and ow != w2 and ow != w3:
                                yield (w1, w2, w3), (ow,)

    if in1:
        max_in1 = max(in1)
        for i in range(n_out):
            w1, h1 = out_wh[i]
            if h1 >= max_in1:
                continue
            for j in range(i + 1, n_out):
                h12 = h1 + out_wh[j][1]
                if h12 >= max_in1:
                    continue
                w2 = out_wh[j][0]
                for idx in range(j + 1, n_out):
                    s = h12 + out_wh[idx][1]
                    if s in in1:
                        w3 = out_wh[idx][0]
                        for iw in in1[s]:
                            if iw != w1 and iw != w2 and iw != w3:
                                yield (iw,), (w1, w2, w3)


def build_configurations(W, H, dims, X, raw_max_cols=16000, pruned_max_cols=8500):
    """Build balanced degree-<=4 seam configurations on X and prune to a fixed point."""
    X_set = set(X)
    sorted_X = sorted(X_set)
    sorted_dims = sorted(dims.items())
    L = defaultdict(list)
    R = defaultdict(list)
    for x in sorted_X:
        for w, h in sorted_dims:
            if x + w in X_set:
                L[x + w].append((w, h))
                R[x].append((w, h))
    source = [((0, w),) for w, _ in R[0]]
    if not source:
        return {}
    S = {0: source}
    total_cols = len(source)
    for x in sorted_X:
        if x == 0 or x == W:
            continue
        if not L[x] or not R[x]:
            continue
        opts = []
        for iws, ows in balanced_deg4(L[x], R[x], H):
            group = tuple((x - w, x) for w in iws) + tuple((x, x + w) for w in ows)
            opts.append(group)
            total_cols += 1
            if raw_max_cols and total_cols > raw_max_cols:
                return None
        if opts:
            S[x] = opts
    while 0 in S:
        starts, ends = set(), set()
        for x, groups in S.items():
            for group in groups:
                for edge in group:
                    (starts if edge[0] == x else ends).add(edge)
        good = {e for e in starts if e[1] == W or e in ends}
        if starts == good and ends <= good:
            if pruned_max_cols and sum(len(g) for g in S.values()) > pruned_max_cols:
                return None
            return S
        C = {}
        for x, groups in S.items():
            opts = [g for g in groups if all(e in good for e in g)]
            if opts:
                C[x] = opts
        S = C
    return {}


def solve_mip_board(W, H, k, dims, S, time_limit=5.0, max_cuts=30):
    """Solve the seam-configuration 0-1 MILP with lazy exact 2D packing cuts."""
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

    t0 = time.perf_counter()
    mip_calls = 0
    rejected = 0
    while rejected < max_cuts:
        rem = time_limit - (time.perf_counter() - t0)
        if rem <= 0.05:
            return None, {
                "status": "timeout",
                "cols": len(columns),
                "rows": len(lo),
                "mip_calls": mip_calls,
                "rejected": rejected,
            }
        mat = coo_matrix(
            (V, (I, J)), shape=(len(lo), len(columns)), dtype=float
        ).tocsc()
        answer = milp(
            np.zeros(len(columns)),
            integrality=1,
            bounds=Bounds(0, 1),
            constraints=LinearConstraint(mat, lo, hi),
            options={"time_limit": rem},
        )
        mip_calls += 1
        if answer.status == 2:
            return None, {
                "status": "infeasible",
                "cols": len(columns),
                "rows": len(lo),
                "mip_calls": mip_calls,
                "rejected": rejected,
            }
        if answer.status != 0 or answer.x is None:
            return None, {
                "status": f"status_{answer.status}",
                "cols": len(columns),
                "rows": len(lo),
                "mip_calls": mip_calls,
                "rejected": rejected,
            }
        selected = [j for j, z in enumerate(answer.x) if z > 0.5]
        arcs = sorted(
            e for j in selected for e in columns[j][1] if e[0] == columns[j][0]
        )
        if len(arcs) != k or len({b - a for a, b in arcs}) != k:
            raise ArithmeticError("Invalid MILP incumbent")
        tiles = pack(W, H, dims, arcs)
        if tiles is not None:
            return strictify(W, H, tiles), {
                "status": "verified",
                "cols": len(columns),
                "rows": len(lo),
                "mip_calls": mip_calls,
                "rejected": rejected,
                "secs": time.perf_counter() - t0,
            }
        row([(j, 1) for j in selected], 0, len(selected) - 1)
        rejected += 1
    return None, {
        "status": "max_cuts",
        "cols": len(columns),
        "rows": len(lo),
        "mip_calls": mip_calls,
        "rejected": rejected,
    }


def _solve_board(task):
    rank_A, A, W, H, k, raw_max_cols, pruned_max_cols, seconds = task
    ds = divisors(A)
    ws = [w for w in ds if w * k > W and w < W]
    if len(ws) < k:
        return (rank_A, A, W, H, k, None, {"status": "too_few_widths"})
    dims = {w: A // w for w in ws}
    X = {0, W}
    for w in ws:
        X.add(w)
        X.add(W - w)
    S = build_configurations(
        W, H, dims, X, raw_max_cols=raw_max_cols, pruned_max_cols=pruned_max_cols
    )
    if S is None:
        return (rank_A, A, W, H, k, None, {"status": "too_many_cols"})
    if not S:
        return (rank_A, A, W, H, k, None, {"status": "no_support"})
    sol, st = solve_mip_board(W, H, k, dims, S, time_limit=seconds)
    return (rank_A, A, W, H, k, sol, st)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--limit", type=int, default=5_000_000, help="Upper bound for exact tau(A) sieve"
    )
    p.add_argument(
        "--top-areas", type=int, default=15, help="Number of highest-tau(A) areas to test"
    )
    p.add_argument("--min-k", type=int, default=19)
    p.add_argument("--max-k", type=int, default=28)
    p.add_argument("--max-aspect", type=float, default=3.0)
    p.add_argument(
        "--max-cols",
        type=int,
        default=16000,
        help="Raw seam-configuration cap before fixed-point pruning (0 = unlimited)",
    )
    p.add_argument(
        "--pruned-max-cols",
        type=int,
        default=8500,
        help="Pruned column cap passed to HiGHS (0 = unlimited)",
    )
    p.add_argument("--seconds", type=float, default=5.0, help="Per-MILP time limit")
    p.add_argument("--workers", type=int, default=4)
    p.add_argument(
        "--find-all", action="store_true", help="Continue searching after first discovery"
    )
    p.add_argument("--csv", type=Path, help="Save verified solution CSV")
    p.add_argument("--json", type=Path, help="Save search summary and discoveries JSON")
    args = p.parse_args()

    if not (2 <= args.min_k <= args.max_k and args.limit >= 1 and args.top_areas >= 1):
        p.error("Invalid search bounds")

    t0 = time.perf_counter()
    areas = top_tau_integers(args.limit, args.top_areas)
    print(
        f"Sieved global top {len(areas)} integers <= {args.limit} by tau(A) "
        f"in {time.perf_counter() - t0:.2f} s:",
        flush=True,
    )
    for i, (a, t) in enumerate(areas, 1):
        print(f"  #{i:2d}: A={a:8d} tau={t}", flush=True)

    summary_rows = []
    discoveries = []
    total_mip = 0
    total_to = 0
    total_big = 0

    with mp.Pool(processes=args.workers) as pool:
        for k in range(args.min_k, args.max_k + 1):
            tasks = []
            seen = set()
            for rank_A, (A, _tau) in enumerate(areas, 1):
                for W in divisors(A):
                    H = k * (A // W)
                    if W == H:
                        continue
                    ratio = W / H if W > H else H / W
                    if ratio > args.max_aspect:
                        continue
                    if (W, H) in seen:
                        continue
                    seen.add((W, H))
                    tasks.append(
                        (
                            rank_A,
                            A,
                            W,
                            H,
                            k,
                            args.max_cols,
                            args.pruned_max_cols,
                            args.seconds,
                        )
                    )
            tk = time.perf_counter()
            k_mip = k_inf = k_to = k_big = k_found = 0
            stopped_early = False
            for rank_A, A, W, H, _, sol, st in pool.imap_unordered(_solve_board, tasks):
                s = st["status"]
                if s == "too_many_cols":
                    k_big += 1
                    total_big += 1
                elif s in ("infeasible", "timeout", "status_1", "max_cuts", "verified"):
                    k_mip += 1
                    total_mip += 1
                    if s == "infeasible":
                        k_inf += 1
                    elif s in ("timeout", "status_1"):
                        k_to += 1
                        total_to += 1
                if sol is not None:
                    k_found += 1
                    rec = {
                        "k": k,
                        "tau_rank": rank_A,
                        "tile_area_primitive": A,
                        "board_searched": [W, H],
                        "stats": st,
                        "result": sol,
                    }
                    discoveries.append(rec)
                    print(
                        f"\nVERIFIED DISCOVERY #{len(discoveries)}: k={k} on "
                        f"{sol['width']} x {sol['height']} "
                        f"(primitive={sol['primitive']}, area={sol['area']}, "
                        f"scales={sol['scales']})\n"
                        f"  global tau rank #{rank_A}: A={A}, board={W}x{H}, "
                        f"cols={st['cols']}, mip_secs={st['secs']:.2f}s, "
                        f"elapsed={time.perf_counter() - t0:.2f}s",
                        flush=True,
                    )
                    if args.csv:
                        out_path = (
                            args.csv
                            if len(discoveries) == 1
                            else args.csv.with_stem(
                                f"{args.csv.stem}_{len(discoveries)}"
                            )
                        )
                        write_csv(out_path, sol["tiles"])
                    if not args.find_all:
                        stopped_early = True
                        pool.terminate()
                        break
            row = {
                "k": k,
                "boards": len(tasks),
                "mip": k_mip,
                "infeasible": k_inf,
                "timeout": k_to,
                "skipped_cols": k_big,
                "found": k_found,
                "secs": round(time.perf_counter() - tk, 2),
            }
            summary_rows.append(row)
            print(
                f"k={k:2d} done in {row['secs']:.1f}s (total {time.perf_counter() - t0:.1f}s): "
                f"boards={row['boards']} mip={k_mip} infeasible={k_inf} "
                f"timeout={k_to} skipped={k_big} found={k_found}",
                flush=True,
            )
            if stopped_early:
                break

    elapsed = time.perf_counter() - t0
    print(
        f"Done in {elapsed:.2f}s: total_mip={total_mip} total_timeout={total_to} "
        f"total_skipped={total_big} verified={len(discoveries)}",
        flush=True,
    )
    if args.json:
        args.json.write_text(
            json.dumps(
                {
                    "params": {
                        "limit": args.limit,
                        "top_areas": args.top_areas,
                        "min_k": args.min_k,
                        "max_k": args.max_k,
                        "max_aspect": args.max_aspect,
                        "max_cols": args.max_cols,
                        "pruned_max_cols": args.pruned_max_cols,
                        "seconds": args.seconds,
                    },
                    "areas": [{"rank": i, "A": a, "tau": t} for i, (a, t) in enumerate(areas, 1)],
                    "by_k": summary_rows,
                    "discoveries": discoveries,
                },
                indent=2,
            ),
            encoding="utf-8",
        )


if __name__ == "__main__":
    main()
