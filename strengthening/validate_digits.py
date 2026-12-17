"""Check every model row on the reference assignment and run exact presolve."""

import csv
from math import factorial
from pathlib import Path
from time import perf_counter

import numpy as np
from strong import build
from support import supports


def check(path, universal=False, bits=5, cuts=None):
    with Path(path).open() as file:
        raw = [
            tuple(int(row[field]) for field in ("x", "y", "width", "height"))
            for row in csv.DictReader(file)
        ]
    k = len(raw)
    W = max(x + w for x, y, w, h in raw)
    H = max(y + h for x, y, w, h in raw)
    F = factorial(k) if universal else k * factorial(k - 2)

    def scale(v, d):
        if (v * F) % d:
            raise ValueError("Coordinate outside the factorial grid")
        return v * F // d

    tiles = [(scale(x, W), scale(y, H), scale(w, W), scale(h, H)) for x, y, w, h in raw]
    model, data, decode = build(
        k, bits=bits, universal=universal, witness=tiles, cuts=cuts
    )
    con = model["constraints"]
    A = con.A.astype(np.int64)
    assert (A.data == con.A.data).all()
    bounds = model["bounds"]
    assert (bounds.lb <= data).all() and (data <= bounds.ub).all()
    y = A @ data
    invalid = np.nonzero((y < con.lb) | (y > con.ub))[0]
    if invalid.size:
        raise ValueError(f"Invalid model rows {invalid[:10]}")
    assert len(decode(data)) == k == 24
    print(
        f"Verified {k} tiles, universal={universal}, base={2**bits}, shape={A.shape}, nnz={A.nnz}"
    )


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "csv",
        type=Path,
        nargs="?",
        default=Path(__file__).resolve().parents[1] / "examples" / "solution.csv",
    )
    parser.add_argument("--residue", action="store_true")
    args = parser.parse_args()
    for k in range(2, 11):
        start = perf_counter()
        result = supports(k)
        if result["possible"]:
            raise RuntimeError(f"Unresolved at k={k}")
        print(result, round(perf_counter() - start, 4))
    check(args.csv)
    check(args.csv, universal=True)
    check(args.csv, bits=8)
    if args.residue:
        from residue import add_cuts

        check(args.csv, cuts=add_cuts)
