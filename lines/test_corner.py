"""Exact checks of the signed-residue cuts using Python's standard library."""

import csv
import sys
from itertools import product
from pathlib import Path
from random import Random

from corner import cuts, forbidden_cubes, possible, projections, separate


def check_conflicts():
    for m in range(1, 4):
        for sub in range(1 << (1 << m)):
            allowed = [mask for mask in range(1 << m) if sub & (1 << mask)]
            cubes = list(forbidden_cubes(m, allowed))
            for mask in range(1 << m):
                hit = any((p & mask) == p and not n & mask for p, n in cubes)
                assert hit == (mask not in allowed)


def check_partitions():
    # Corner cancellation does not require equal area. Split a rectangle
    # at random integer positions and exercise different moduli directly.
    rng = Random(2)
    checks = 0
    for _ in range(40):
        W, H = rng.randrange(3, 15), rng.randrange(3, 15)
        tiles = [(W, H)]
        for _ in range(4):
            i = rng.choice([i for i, (w, h) in enumerate(tiles) if max(w, h) > 1])
            w, h = tiles.pop(i)
            if w > 1 and (h == 1 or rng.randrange(2)):
                d = rng.randrange(1, w)
                tiles.extend(((d, h), (w - d, h)))
            else:
                d = rng.randrange(1, h)
                tiles.extend(((w, d), (w, h - d)))
        for q, r in product(range(2, 10), repeat=2):
            if W % q and H % r:
                continue
            items = tuple(sorted((w % q, h % r) for w, h in tiles if w % q and h % r))
            assert possible(q, r, items)
            checks += 1
    print("Actual small tiling projections checked", checks)


def check_reference(path):
    with open(path) as fp:
        data = [
            tuple(map(int, (r["x"], r["y"], r["width"], r["height"])))
            for r in csv.DictReader(fp)
        ]
    W = max(x + w for x, y, w, h in data)
    H = max(y + h for x, y, w, h in data)
    k = len(data)
    A = W * H // k
    dims = [d for d in range(W // k + 1, W) if A % d == 0]
    chosen = {dims.index(w) for x, y, w, h in data}
    assert len(chosen) == k == 24
    count = 0
    for ids, masks in projections(W, H, k, dims, 7):
        actual = sum(1 << j for j, i in enumerate(ids) if i in chosen)
        assert actual in masks
    for p, n, u in cuts(W, H, k, dims, 7):
        assert len(chosen.intersection(p)) - len(chosen.intersection(n)) <= u
        count += 1
        assert len(p) == 1
    assert not list(separate(W, H, k, dims, chosen))
    # A conflict generated on a different trial choice must nevertheless
    # hold for the known valid 24-label set.
    trials = list(separate(W, H, k, dims, range(k)))
    assert trials
    for p, n, u in trials:
        assert len(p) == 1 and p[0] < k and all(i >= k for i in n)
        assert len(chosen.intersection(p)) - len(chosen.intersection(n)) <= u
    print("Reference rows checked", count, "lazy cuts checked", len(trials))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled")
    check_conflicts()
    check_partitions()
    check_reference(
        sys.argv[1]
        if len(sys.argv) > 1
        else Path(__file__).resolve().parents[1] / "examples" / "solution.csv"
    )
