"""Verify the CSV, solve the successful projected instance from scratch,
and test the unrestricted MILP on the corresponding exact assignment.

Only this test harness reads a witness. search.py and frame.py do not.
"""

import csv
import json
from math import factorial
from pathlib import Path

import numpy as np

from complete import build
from search import Limits, pack, solve_instance, solve_mip, verify

base = Path(__file__).parent / "examples"


def require(value, message):
    if not value:
        raise ValueError(message)


def main():
    run = json.loads((base / "run.json").read_text())
    result = run["result"]
    W, H = result["width"], result["height"]
    with (base / "solution.csv").open() as f:
        tiles = [
            tuple(int(r[h]) for h in ("x", "y", "width", "height"))
            for r in csv.DictReader(f)
        ]
    k = len(tiles)
    require(
        k == 24 and result["tiles"] == list(map(list, tiles)), "Log and CSV disagree"
    )
    print("Exact geometry", verify(W, H, tiles))
    # Synthetic packing test. Total height is 11 in every column, but this
    # assignment cannot stack. This also exercises the exclusion cut. These
    # heights need not give equal areas to test the packing subproblem.
    arcs = [(0, 1), (0, 7), (1, 3), (1, 15), (3, 7), (3, 31), (7, 15), (15, 31)]
    heights = [8, 3, 4, 4, 2, 2, 5, 9]
    dims = {b - a: h for (a, b), h in zip(arcs, heights)}
    require(pack(31, 11, dims, arcs) is None, "Nonstackable projection accepted")
    groups = {0: [(arcs[0],), (arcs[1],)]}
    for x in (1, 3, 7, 15):
        groups[x] = [tuple(e for e in arcs if x in e)]
    cut = {"mip_calls": 0, "rejected": 0}
    require(
        solve_mip(31, 11, len(arcs), dims, groups, cut) is None
        and cut["rejected"] == 1,
        "Exclusion cut was not used",
    )
    # The primitive tiling has two rotated pairs. Test the stricter checker.
    primitive = [(x, y // 2, w, h // 2) for x, y, w, h in tiles]
    verify(W, H // 2, primitive, strict=False)
    try:
        verify(W, H // 2, primitive)
    except ValueError as e:
        require("Congruent" in str(e), "Expected a rotation conflict")
    else:
        raise ValueError("Primitive layout should have been rejected")
    row = run["records"][-1]
    stats, found = solve_instance(k, row["v"], Limits(**run["limits"]), audit=True)
    require(found is not None and stats["status"] == "verified", "Could not reproduce")
    require((found["width"], found["height"]) == (W, H), "Unexpected scale")
    print("Projected solve", stats)
    for universal in (True, False):
        F = factorial(k) if universal else k * factorial(k - 2)

        def rescale(x, L, F=F):
            require(x * F % L == 0, "Factorial grid mismatch")
            return x * F // L

        witness = [
            (rescale(x, W), rescale(y, H), rescale(w, W), rescale(h, H))
            for x, y, w, h in tiles
        ]
        model, values, decode = build(k, universal=universal, witness=witness)
        con = model["constraints"]
        A = con.A.astype(np.int64)
        require(np.all(A.data == con.A.data), "Nonintegral entry")
        bounds = model["bounds"]
        require(
            np.all(values >= bounds.lb) and np.all(values <= bounds.ub), "Domain error"
        )
        totals = A @ values
        require(
            np.all(totals >= con.lb) and np.all(totals <= con.ub),
            "Constraint violation",
        )
        require(len(decode(values)) == k, "Invalid packing")
        print(
            "All rows checked with integers",
            "full" if universal else "first count",
            "rows",
            A.shape[0],
            "columns",
            A.shape[1],
            "grid",
            F,
        )
    print("PASS")


if __name__ == "__main__":
    main()
