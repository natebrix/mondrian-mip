"""Pipe ./line_bound --models into this script to check the residual 12-piece models.

Requires line_certificate.py alongside this script. Checking the included proof
uses Python's standard library. Only --make needs optional python-sat.
"""

import argparse
import json
import sys
from itertools import combinations
from pathlib import Path

from line_certificate import check, factors, prove


def model_clauses(model):
    k, W, H = (model[s] for s in ("k", "W", "H"))
    area, rem = divmod(W * H, k)
    D = model["widths"]
    if rem or len(set(D)) != len(D) or any(area % d for d in D):
        raise ValueError("Invalid primitive board")
    keys = range(len(D))
    row = list(map(set, model["rows"]))
    col = list(map(set, model["cols"]))
    R = range(len(D) + 1, len(D) + len(row) + 1)
    C = range(R.stop, R.stop + len(col))
    for r in row:
        if sum(D[i] for i in r) != W:
            raise ValueError("Invalid row pattern")
    for c in col:
        if sum(area // D[i] for i in c) != H:
            raise ValueError("Invalid column pattern")

    yield [i + 1 for i in keys]
    for i in keys:
        for ids, pats in ((R, row), (C, col)):
            hit = [j for j, t in zip(ids, pats) if i in t]
            yield [-(i + 1), *hit]
            for j in hit:
                yield [i + 1, -j]
    for i, r in zip(R, row):
        for j, c in zip(C, col):
            if len(r & c) != 1:
                yield [-i, -j]
    for p in factors(area):
        yield [i + 1 for i in keys if D[i] % p]
        yield [i + 1 for i in keys if (area // D[i]) % p]
    for i, j in combinations(sorted(keys, key=lambda i: D[i]), 2):
        yield [-(i + 1), -(j + 1)] + [
            s for s, m in zip(R, row) if i in m and j not in m
        ]
        yield [-(i + 1), -(j + 1)] + [
            s for s, m in zip(C, col) if j in m and i not in m
        ]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("proof", type=Path)
    parser.add_argument("--make", action="store_true")
    args = parser.parse_args()
    models = [json.loads(s) for s in sys.stdin if s.strip()]
    if (
        len(models) != 19
        or len({(m["W"], m["H"]) for m in models if m["k"] == 12}) != 19
    ):
        raise ValueError("Expected 19 distinct residual 12-piece boards")
    data = [] if args.make else json.loads(args.proof.read_text())
    count = steps = 0
    for i, m in enumerate(models):
        W, H = m["W"], m["H"]
        formula = list(model_clauses(m))
        if args.make:
            data.append([W, H, prove(formula)])
        if i >= len(data) or len(data[i]) != 3 or data[i][:2] != [W, H]:
            raise ValueError(f"Wrong board {W} x {H}")
        check(formula, data[i][2])
        steps += len(data[i][2])
        count += len(formula)
        print(
            f"{W} x {H}: {len(formula)} clauses, {len(data[i][2])} RUP steps",
            flush=True,
        )
    if len(models) != len(data):
        raise ValueError("Unexpected extra proofs")
    if args.make:
        args.proof.write_text(json.dumps(data, separators=(",", ":")) + chr(10))
    print(
        f"Verified {len(models)} residual models, {count} inequalities and {steps} RUP steps"
    )


if __name__ == "__main__":
    main()
