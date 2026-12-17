"""Replicate the final line-family search as a MILP, using SciPy >= 1.9.

Run ./line_bound --models | python line_mip.py after compiling line_bound.cpp.
The C++ depth-first search independently checks each MILP exclusion.
"""

import argparse
import json
import sys

from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


def valuation(n, p):
    j = 0
    while n % p == 0:
        n //= p
        j += 1
    return j


def solve(model, dense=False):
    k = model["k"]
    widths = model["widths"]
    rows, cols, data, low, high = [], [], [], [], []
    count = 0

    def variables(n):
        nonlocal count
        count += n
        return range(count - n, count)

    def constrain(terms, lower, upper):
        for j, a in terms:
            rows.append(len(low))
            cols.append(j)
            data.append(a)
        low.append(lower)
        high.append(upper)

    labels = variables(len(widths))
    constrain([(x, 1) for x in labels], k, k)
    for prime, profiles in model["profiles"].items():
        choice = variables(len(profiles))
        constrain([(x, 1) for x in choice], 1, 1)
        for exponent in range(len(profiles[0])):
            line = [
                (x, 1)
                for x, w in zip(labels, widths)
                if valuation(w, int(prime)) == exponent
            ]
            line.extend((x, -q[exponent]) for x, q in zip(choice, profiles))
            constrain(line, 0, 0)

    if dense:
        axes = []
        for key in ("rows", "cols"):
            lines = list(map(set, model[key]))
            chosen = variables(len(lines))
            edge = variables(len(lines))
            axes.append(list(zip(chosen, lines)))
            # Two disjoint lines form the opposite boundaries of this axis.
            constrain([(x, 1) for x in edge], 2, 2)
            for b, x, tiles in zip(edge, chosen, lines):
                constrain([(b, 1), (x, -1)], -1, 0)
                for i in tiles:
                    constrain([(x, 1), (labels[i], -1)], -1, 0)
            for i, t in enumerate(labels):
                ids = [j for j, tiles in enumerate(lines) if i in tiles]
                constrain([(edge[j], 1) for j in ids], 0, 1)
                constrain([(chosen[j], 1) for j in ids] + [(t, -1)], 0, len(ids))

        # Every selected row intersects every selected column in one label.
        for x, row in axes[0]:
            for y, col in axes[1]:
                if len(row & col) != 1:
                    constrain([(x, 1), (y, 1)], 0, 1)

        integer, upper = 1, 1
    else:
        W, H = model["W"], model["H"]
        A = W * H // k
        heights = [A // w for w in widths]
        upper = [1] * count
        integer = [1] * count
        axes = []
        for key, length, dimensions in [("rows", H, heights), ("cols", W, widths)]:
            lines = list(map(set, model[key]))
            weights = variables(len(lines))
            upper.extend([length] * len(lines))
            integer.extend([0] * len(lines))
            support = {}
            for i, t in enumerate(labels):
                ids = [j for j, line in enumerate(lines) if i in line]
                constrain([(weights[j], 1) for j in ids] + [(t, -dimensions[i])], 0, 0)
                for j in ids:
                    for other in lines[j]:
                        if i < other:
                            support.setdefault((i, other), []).append(weights[j])
            constrain([(w, 1) for w in weights], length, length)
            axes.append(support)
        # A pair of tiles cannot overlap in projection on both axes.
        for pair in sorted(set(axes[0]) & set(axes[1])):
            z = variables(1)[0]
            upper.append(1)
            integer.append(1)
            h = min(heights[i] for i in pair)
            w = min(widths[i] for i in pair)
            constrain([(x, 1) for x in axes[0][pair]] + [(z, -h)], -h, 0)
            constrain([(x, 1) for x in axes[1][pair]] + [(z, w)], 0, w)

    A = coo_matrix((data, (rows, cols)), shape=(len(low), count)).tocsc()
    result = milp(
        [0.0] * count,
        integrality=integer,
        bounds=Bounds(0, upper),
        constraints=LinearConstraint(A, low, high),
    )
    if result.status != 2:
        raise RuntimeError(result.message)
    return A.shape


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--thirteen", action="store_true", help="Check the separate 13-piece stream"
    )
    parser.add_argument(
        "--dense",
        action="store_true",
        help="Explicit conflicting line pairs instead of line thicknesses. Slow at 13.",
    )
    args = parser.parse_args()
    thirteen = args.thirteen
    boards = set()
    expected = 146 if thirteen else 19
    total = 0
    for line in sys.stdin:
        model = json.loads(line)
        if model["k"] != (13 if thirteen else 12):
            raise RuntimeError("Unexpected tile count")
        board = model["W"], model["H"]
        if board in boards:
            raise RuntimeError(f"Repeated board {board}")
        boards.add(board)
        rows, cols = solve(model, dense=args.dense)
        total += 1
        print(
            f"{model['k']} pieces, {model['W']} x {model['H']}, "
            f"{cols} variables, {rows} constraints, infeasible",
            flush=True,
        )
    if total != expected:
        raise RuntimeError(f"Expected {expected} models, received {total}")
