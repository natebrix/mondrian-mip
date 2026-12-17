"""Build local necessary equations for a future 19-piece census.

Usage: python tables.py [--output FILE.jsonl]. Not a full board search.
"""

import argparse
import json
import runpy
from contextlib import nullcontext
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
# The two generators use the same coefficient order (W, w_1, ..., w_r).
contraction = runpy.run_path(str(ROOT / "18/contract.py"))["rules"]
slabs = runpy.run_path(str(ROOT / "17/generate.py"))["systems"]
EXPECTED = {17: (1, 1), 13: (25, 51), 11: (253, 2109), 7: (18, 26)}


def cases(p):
    if p != 7:
        for residues, choices in sorted(contraction(p, 19 - p).items()):
            for matrix, values in sorted(choices.items()):
                yield residues, tuple(row for row in matrix if any(row)), values
        return
    # Fourteen ordinary labels can come from two components. Use only
    # the consecutive-slab argument, with five exceptional labels.
    for residues, choices in slabs(7, 5):
        for matrix, patterns in sorted(choices.items()):
            # Give successive slabs thicknesses 1, 2, 4, ... . This checks
            # the linear equations independently of possible height data.
            full = (1 << len(patterns)) - 1
            widths = [
                sum(((mask >> i) & 1) << j for j, mask in enumerate(patterns))
                for i in range(5)
            ]
            yield residues, matrix, (full, *widths)


def build(p, output):
    seen = set()
    count = 0
    for residues, matrix, values in cases(p):
        if len(set(values)) != len(residues) + 1 or any(
            not 0 < x < values[0] for x in values[1:]
        ):
            raise RuntimeError("Degenerate test flow")
        for row in matrix:
            if len(row) != len(values) or sum(v * c for v, c in zip(values, row)) != 0:
                raise RuntimeError("Failed equation check")
        seen.add(residues)
        count += 1
        if output is not None:
            print(
                json.dumps({"p": p, "residues": residues, "equations": matrix}),
                file=output,
            )
    if (len(seen), count) != EXPECTED[p]:
        raise RuntimeError(f"Unexpected table size at {p}")
    print(p, len(seen), count, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    print("prime signatures systems")
    with args.output.open("w") if args.output else nullcontext() as out:
        for p in (17, 13, 7, 11):
            build(p, out)
