"""Check large-prime cuts on all 23-piece table entries and the actual witness."""

import argparse
import csv
from math import factorial
from pathlib import Path

from residue import add_cuts, histograms


class CheckRows:
    """Construct a trial assignment from the cut builder's own witness callback."""

    def __init__(self):
        self.ok = True
        self.values = []
        self.rows = 0
        self.nonzeros = 0

    def var(self, v, hi=1):
        if not 0 <= v <= hi:
            self.ok = False
        self.values.append(v)
        return len(self.values) - 1

    def row(self, terms, lo, hi=None):
        total = sum(self.values[i] * c for i, c in terms)
        if not lo <= total <= (hi if hi is not None else lo):
            self.ok = False
        self.rows += 1
        self.nonzeros += len(terms)

    def exact(self, idx):
        return sum(32**i * self.values[j] for i, j in enumerate(idx))

    def build(self, k, pairs, primes=None):
        F = k * factorial(k - 2)
        n = (F.bit_length() + 4) // 5

        def encode(x):
            return [self.var((x >> 5 * i) % 32, 31) for i in range(n)]

        digits = [(encode(w), encode(h)) for w, h in pairs]
        old = len(self.values)
        sizes = add_cuts(k, F, 32, digits, self.var, self.row, self.exact, primes)
        self.columns = len(self.values) - old
        return sizes


def synthetic(k, p, hist):
    # Test residues only. These lengths need not tile. Take p multiples of
    # p^2 in the active direction, and k-p widths of valuation one.
    F = k * factorial(k - 2)
    yield from [(p * p, 1)] * p
    for r, c in enumerate(hist, 1):
        w = (F * r) % (p * p)
        h = (F * pow(k * r, -1, p)) % (p * p)
        yield from [(w, h)] * c


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("solution", type=Path, help="Path to examples/solution.csv")
    args = ap.parse_args()
    cases = 0
    for p, n in [(13, 302), (17, 8), (19, 3)]:
        table = histograms(23, p)
        assert len(table) == n
        for hist in table:
            assert sum(hist) == 23 - p
            pairs = list(synthetic(23, p, hist))
            for trial in (pairs, [(h, w) for w, h in pairs]):
                test = CheckRows()
                test.build(23, trial, [p])
                assert test.ok
                cases += 1
    bad = CheckRows()
    bad.build(23, list(synthetic(23, 19, [0, 4, 0, 0, 0, 0, 0, 0, 0])), [19])
    assert not bad.ok
    print(
        "Accepted synthetic active cases", cases, "and rejected the excluded histogram"
    )
    basic = CheckRows()
    sizes = basic.build(23, [(0, 0)] * 23)
    print(
        "k=23",
        sizes,
        "added columns",
        basic.columns,
        "rows",
        basic.rows,
        "nonzeros",
        basic.nonzeros,
    )
    with args.solution.open() as f:
        data = list(csv.DictReader(f))
    F = 24 * factorial(22)
    assert F % 16128 == F % 13200 == 0 and len(data) == 24
    pairs = [
        (int(t["width"]) * (F // 16128), int(t["height"]) * (F // 13200)) for t in data
    ]
    check = CheckRows()
    sizes = check.build(24, pairs)
    assert check.ok
    print("k=24", sizes, "accepted benchmark lengths")


if __name__ == "__main__":
    main()
