"""An explicit edge-choice MILP and a verifier for the implicit version.

Use 'python network.py info 23' for the size of a single graph model.
Use 'python network.py solve 7 path/to/7.txt' for a small plantri batch.
Use 'python network.py check ../examples/solution.csv' for both witness axes.
"""

import argparse
import csv
from math import factorial
from pathlib import Path


def domain(k):
    """All nonspanning integer lengths on the first-count grid."""
    F = k * factorial(k - 2)
    A = F * F // k
    rest = A
    previous = [1]
    for prime in range(2, k + 1):
        if rest % prime:
            continue
        base = list(previous)
        power = 1
        while rest % prime == 0:
            power *= prime
            rest //= prime
            previous.extend(x * power for x in base if x * power < F)
    if rest != 1:
        raise ValueError("Unfactored residual")
    return F, A, sorted(d for d in previous if k * d > F)


def parse(line, k):
    n, code = line.split()
    n = int(n)
    adj = [[ord(v) - 97 for v in row] for row in code.split(",")]
    if len(adj) != n or any(len(g) != len(set(g)) or len(g) < 3 for g in adj):
        raise ValueError("Bad adjacency")
    if not all(
        0 <= v < n and v != u and u in adj[v] for u, g in enumerate(adj) for v in g
    ):
        raise ValueError("Invalid adjacency")
    edges = sorted((u, v) for u, g in enumerate(adj) for v in g if u < v)
    if len(edges) != k + 1:
        raise ValueError("Edge count mismatch")
    return n, edges


def build(n, edges, limit=250000):
    """Materialize all columns for small instances. Larger ones use scan.cpp."""
    import numpy as np
    from scipy.optimize import Bounds, LinearConstraint
    from scipy.sparse import coo_matrix

    k = len(edges) - 1
    F, A, D = domain(k)
    ncols = len(edges) * (1 + 2 * len(D))
    if ncols > limit or F > 10**8:
        raise ValueError("Model too large for this explicit demo. Use scan.cpp.")
    # The first |E| rows select one column per edge, then one marked
    # edge globally. One equality per edge matches potential differences.
    # Each vertex conserves flow, and each length can be chosen at most once.
    mark = len(edges)
    drop = mark + 1
    balance = drop + len(edges)
    distinct = balance + n
    I, J, V = [], [], []

    def add(i, j, v):
        I.append(i)
        J.append(j)
        V.append(v)

    j = 0
    for e, (u, v) in enumerate(edges):
        add(drop + e, ncols + v, -1)
        add(drop + e, ncols + u, 1)
        for t, d in enumerate([F] + D):
            # Choose the orientation of the marked edge by reflecting if needed.
            for s in (1, -1) if t else (1,):
                h = A // d if t else -F
                add(e, j, 1)
                add(drop + e, j, s * d)
                add(balance + u, j, s * h)
                add(balance + v, j, -s * h)
                add(distinct + t - 1 if t else mark, j, 1)
                j += 1
    lo = [1] * drop + [0] * (distinct - drop + len(D))
    hi = [1] * drop + [0] * (distinct - drop) + [1] * len(D)
    matrix = coo_matrix((V, (I, J)), shape=(len(lo), ncols + n)).tocsc()
    return {
        "c": np.zeros(ncols + n),
        "integrality": np.ones(ncols + n),
        "bounds": Bounds(0, [1] * ncols + [F] * n),
        "constraints": LinearConstraint(matrix, lo, hi),
    }


def validate_assignment(heights, pairs, pole):
    """Check the selected columns without allocating any unused columns."""
    k = len(pairs) - 1
    F = k * factorial(k - 2)
    A = F * F // k
    used = set()
    flow = [0] * len(heights)
    if sorted(heights) != list(heights) or (heights[0], heights[-1]) != (0, F):
        raise ValueError("Invalid potentials")
    if len(set(pairs)) != k + 1 or pairs.count(pole) != 1:
        raise ValueError("Not a simple marked graph")
    for u, v in pairs:
        d = heights[v] - heights[u]
        if (u, v) == pole:
            if d != F:
                raise ValueError("Marked difference")
            h = -F
        else:
            if not (F // k < d < F and A % d == 0 and d not in used):
                raise ValueError("Invalid ordinary column")
            h = A // d
            used.add(d)
        flow[u] += h
        flow[v] -= h
    if any(flow):
        raise ValueError("Flow mismatch")


def witness(csv_path):
    """Check the exact 24-piece assignment and return both seam graphs.

    Each internal cut coordinate of this example has just one connected
    seam. This fixture tests positive controls only. No CSV is used by the scan.
    """
    with Path(csv_path).open() as f:
        tiles = [
            tuple(int(r[j]) for j in ("x", "y", "width", "height"))
            for r in csv.DictReader(f)
        ]
    k = len(tiles)
    F = k * factorial(k - 2)
    for axis in (0, 1):
        spans = [(r[axis], r[axis] + r[axis + 2]) for r in tiles]
        xs = sorted({x for ab in spans for x in ab})
        if any(F * x % xs[-1] for x in xs):
            raise ValueError("Grid mismatch")
        pairs = sorted(
            [(xs.index(a), xs.index(b)) for a, b in spans] + [(0, len(xs) - 1)]
        )
        pole = (0, len(xs) - 1)
        validate_assignment([F * x // xs[-1] for x in xs], pairs, pole)
        adj = [[] for _ in xs]
        for u, v in pairs:
            adj[u].append(chr(97 + v))
            adj[v].append(chr(97 + u))
        yield (
            str(len(xs)) + " " + ",".join("".join(row) for row in adj),
            pairs.index(pole),
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("check").add_argument("csv")
    sub.add_parser("info").add_argument("k", type=int)
    solve = sub.add_parser("solve")
    solve.add_argument("k", type=int)
    solve.add_argument("graphs")
    solve.add_argument("--seconds", type=float, default=10)
    args = parser.parse_args()
    if args.command == "check":
        for line, index in witness(args.csv):
            print(line, "marked bit", index)
    elif args.command == "info":
        F, A, D = domain(args.k)
        print(
            "F",
            F,
            "A",
            A,
            "lengths",
            len(D),
            "binary variables",
            (args.k + 1) * (2 * len(D) + 1),
        )
    else:
        from scipy.optimize import milp

        with Path(args.graphs).open() as f:
            for i, line in enumerate(f, 1):
                model = build(*parse(line, args.k))
                result = milp(**model, options={"time_limit": args.seconds})
                print(i, model["constraints"].A.shape, result.message, flush=True)
