"""Replicate the final line-family search as a MILP, using SciPy >= 1.9.

Run ./line14 --models | python sparse14.py after compiling line14.cpp.
The C++ depth-first search independently checks each MILP exclusion.
"""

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


def solve(model):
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
    expected = 21
    total = 0
    for line in sys.stdin:
        model = json.loads(line)
        if model["k"] != 14:
            raise RuntimeError("Unexpected tile count")
        rows, cols = solve(model)
        total += 1
        print(
            f"{model['k']} pieces, {model['W']} x {model['H']}, "
            f"{cols} variables, {rows} constraints, infeasible",
            flush=True,
        )
    if total != expected:
        raise RuntimeError(f"Expected {expected} models, received {total}")
