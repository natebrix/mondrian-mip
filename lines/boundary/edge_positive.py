"""Positive regression for edge_support and its optional HiGHS formulation."""

import argparse
import csv
import sys
from math import gcd
from pathlib import Path

from edge_replay import mip, run, valuation


def check(x, y, widths, heights, args):
    k = len(widths)
    W = max(t + w for t, w in zip(x, widths))
    H = max(t + h for t, h in zip(y, heights))
    if k != 24 or any(k * w * h != W * H for w, h in zip(widths, heights)):
        raise ValueError("Expected 24 equal-area tiles")

    def lines(start, size):
        return [
            [i for i, (a, b) in enumerate(zip(start, size)) if a <= t < a + b]
            for t in sorted(set(start))
        ]

    profiles = {}
    for p in [2, 3, 5, 7, 11, 13, 17, 19, 23]:
        counts = [0] * (valuation(W * H // k, p) + 1)
        for w in widths:
            counts[valuation(w, p)] += 1
        profiles[p] = [counts]
    board = {
        "W": W,
        "H": H,
        "k": k,
        "widths": widths,
        "rows": lines(y, heights),
        "cols": lines(x, widths),
        "profiles": profiles,
    }
    axes, joint = run(board, args.engine)
    if not joint:
        raise RuntimeError("Rejected the known tiling")
    if args.mip:
        for axis in axes:
            if axis[0] == 0:
                cuts, patterns = sorted({*x, W}), board["cols"]
            else:
                cuts, patterns = sorted({*y, H}), board["rows"]
            thickness = {
                sum(1 << i for i in pattern): b - a
                for pattern, a, b in zip(patterns, cuts, cuts[1:])
            }
            if mip(board, axis, thickness)[0] != 0:
                raise RuntimeError("MILP failed to accept the witness")
    print(f"Retained 24-piece witness on {W} x {H}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--engine", type=Path, default=Path("./edge_support"))
    parser.add_argument("--mip", action="store_true")
    args = parser.parse_args()
    tiles = list(csv.DictReader(sys.stdin))
    x, y, w, h = ([int(t[key]) for t in tiles] for key in ["x", "y", "width", "height"])
    gx, gy = gcd(*w), gcd(*h)
    x, w = ([v // gx for v in entries] for entries in (x, w))
    y, h = ([v // gy for v in entries] for entries in (y, h))
    check(x, y, w, h, args)
    check(y, x, h, w, args)
