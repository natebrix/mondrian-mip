"""Independent start-time checks for the one-axis sweep.

The tiny instances test interval semantics. Their line families are antichains,
a property of exact sums of positive widths. The separate witness test uses
actual equal-area tile lengths.
"""

import argparse
import csv
import subprocess
import sys
from itertools import combinations, pairwise, product
from math import gcd
from pathlib import Path
from random import Random


def cases():
    rng = Random(314159)
    # A forced carry. Labels 1 and 2 end simultaneously, and their successors
    # end at different depths. Further transitions are required.
    yield 4, [3, 1, 1, 3, 2, 1, 1], 7, [], [(0, 1, 2), (0, 3, 4), (3, 5, 6)]
    # A path consisting only of two disjoint slabs must be rejected.
    yield 4, [2, 2, 2, 2], 4, [], [(0, 1), (2, 3)]
    # A valid path and a decoy pattern with a retired label.
    yield 4, [3, 1, 3, 1, 1], 4, [0, 1], [(0, 1), (0, 2), (2, 3), (0, 4)]
    for _ in range(100):
        length = rng.randint(3, 6)
        n = rng.randint(4, 7)
        size = rng.randint(2, min(3, n - 1))
        k = rng.randint(size + 1, min(6, n))
        depth = [rng.randint(1, length - 1) for _ in range(n)]
        forced = rng.sample(range(n), rng.randint(0, k))
        lines = list(combinations(range(n), size))
        rng.shuffle(lines)
        lines = lines[: rng.randint(1, len(lines))]
        yield length, depth, k, forced, lines


def enumerate_starts(case):
    length, depth, k, forced, lines = case
    patterns = {sum(1 << i for i in line) for line in lines}
    if len({len(line) for line in lines}) == 1:
        occupancy = length * len(lines[0])
    else:
        occupancy = None
    optional = sorted(set(range(len(depth))) - set(forced))
    for extra in combinations(optional, k - len(forced)):
        chosen = forced + list(extra)
        if occupancy is not None and sum(depth[i] for i in chosen) != occupancy:
            continue
        for starts in product(*(range(length + 1 - depth[i]) for i in chosen)):
            strips = [0] * length
            for i, s in zip(chosen, starts):
                for t in range(s, s + depth[i]):
                    strips[t] |= 1 << i
            if all(r in patterns for r in strips) and all(
                a & b for a, b in pairwise(strips)
            ):
                return True
    return False


def grid_mip(case):
    import numpy as np
    from scipy.optimize import Bounds, LinearConstraint, milp

    length, depth, k, forced, lines = case
    starts = [(i, s) for i, d in enumerate(depth) for s in range(length + 1 - d)]
    nvars = len(starts) + length * len(lines)
    A = []
    lo = []
    hi = []

    def add(terms, lb, ub):
        row = np.zeros(nvars)
        for j, c in terms:
            row[j] += c
        A.append(row)
        lo.append(lb)
        hi.append(ub)

    add([(j, 1) for j in range(len(starts))], k, k)
    for i in range(len(depth)):
        add([(j, 1) for j, (l, s) in enumerate(starts) if i == l], int(i in forced), 1)
    for t in range(length):
        b = len(starts) + t * len(lines)
        add([(b + j, 1) for j in range(len(lines))], 1, 1)
        for i, d in enumerate(depth):
            terms = [
                (j, 1) for j, (l, s) in enumerate(starts) if l == i and s <= t < s + d
            ]
            terms += [(b + j, -1) for j, line in enumerate(lines) if i in line]
            add(terms, 0, 0)
        if t + 1 < length:
            add(
                [
                    (j, 1)
                    for j, (i, s) in enumerate(starts)
                    if s <= t and t + 1 < s + depth[i]
                ],
                1,
                k,
            )
    result = milp(
        np.zeros(nvars),
        integrality=1,
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(np.array(A), lo, hi),
        options={"presolve": False},
    )
    if result.status not in (0, 2):
        raise RuntimeError(result.message)
    return result.status == 0


def witness():
    tiles = list(csv.DictReader(sys.stdin))
    if len(tiles) != 24:
        raise ValueError("Expected 24-piece CSV on standard input")
    for start, size in [("x", "width"), ("y", "height")]:
        lengths = [int(t[size]) for t in tiles]
        unit = gcd(*lengths)
        starts = [int(t[start]) // unit for t in tiles]
        depth = [t // unit for t in lengths]
        length = max(x + d for x, d in zip(starts, depth))
        patterns = [
            tuple(i for i, (x, d) in enumerate(zip(starts, depth)) if x <= s < x + d)
            for s in sorted(set(starts))
        ]
        yield length, depth, 24, list(range(24)), patterns


def encode(case):
    length, depth, k, forced, lines = case
    yield len(depth), k, length, len(forced), len(lines)
    yield depth
    yield forced
    for line in lines:
        yield len(line), *line


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--probe", type=Path, default=Path("./sweep_probe"))
    p.add_argument("--mip", action="store_true")
    args = p.parse_args()
    tiny = list(cases())
    expected = list(map(enumerate_starts, tiny))
    if args.mip:
        for j, case in enumerate(tiny):
            if grid_mip(case) != expected[j]:
                raise RuntimeError(f"Grid MILP discrepancy at {j}: {case}")
    samples = tiny + list(witness())
    data = "".join(
        " ".join(map(str, row)) + "\n" for case in samples for row in encode(case)
    )
    out = subprocess.run(
        [args.probe.resolve()], input=data, text=True, check=True, capture_output=True
    )
    answers = out.stdout.splitlines()
    if len(answers) != len(samples):
        raise RuntimeError("Wrong answer count")
    for j, (observed, target) in enumerate(zip(answers, expected + [True, True])):
        if observed != str(int(target)):
            raise RuntimeError(f"Sweep discrepancy at {j}: {samples[j]}")
    print(f"Sweep agrees on {len(tiny)} tiny cases with {sum(expected)} feasible")
    if args.mip:
        print("All time-indexed MILPs matched the enumerated start times")
    print("Both directions of the 24-piece witness passed")
