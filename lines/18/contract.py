"""Generate terminal-aware exceptional width equations on contracted seam graphs.

Run with Python 3.9+, no dependencies. The output is compatible with
exceptional.hpp and fast_exceptional.hpp. The default tables use at most five vertices. The 19-piece study also uses six.
"""

from collections import defaultdict
from itertools import combinations, permutations, product
from pathlib import Path


def quotients(r):
    # Vertex 0 represents the single nonempty component of the p retained
    # edges. Every parallel pair must touch 0. By a global reversal we may
    # assume the bottom terminal is 0 if a terminal is contracted.
    for n in range(2, (2 * (r + 1)) // 3 + 1):
        for s, t in [(0, 1)] + ([(1, 2)] if n >= 3 else []):
            pairs = [e for e in combinations(range(1, n), 2) if e != (s, t)]
            for bits in product((0, 1), repeat=len(pairs)):
                outside = [e for e, yes in zip(pairs, bits) if yes]
                left = r - len(outside)
                if left + (s == 0) < 3:
                    continue
                lo = [
                    max(0, 3 - (v in (s, t)) - sum(v in e for e in outside))
                    for v in range(1, n)
                ]
                extra = left - sum(lo)
                if extra < 0:
                    continue
                for delta in product(range(extra + 1), repeat=n - 1):
                    if sum(delta) == extra:
                        yield (
                            n,
                            s,
                            t,
                            outside
                            + [
                                (0, i + 1)
                                for i, (a, b) in enumerate(zip(lo, delta))
                                for _ in range(a + b)
                            ],
                        )


def residuals(p, n, s, t, edges):
    for free in product(range(p), repeat=n - 2):
        z = dict(zip(sorted(set(range(n)) - {s, t}), free))
        z[s], z[t] = 0, 1
        if any(z[i] == z[j] for i, j in edges):
            continue
        b = [0] * n
        b[s], b[t] = -len(edges), len(edges)
        for i, j in edges:
            w = pow(z[j] - z[i], -1, p)
            b[i] += w
            b[j] -= w
        if all(x % p == 0 for x in b):
            yield z


def orientations(n, s, t, edges):
    # Permuting parallel edges makes just the count in each direction matter.
    pairs = sorted(set(edges))
    counts = [edges.count(e) for e in pairs]
    for forward in product(*(range(k + 1) for k in counts)):
        arcs = []
        for e, k, f in zip(pairs, counts, forward):
            arcs += [e] * f + [e[::-1]] * (k - f)
        if any((s and j == s) or i == t for i, j in arcs):
            continue
        # Reverse marker is column zero. Ordinary edges have positive current.
        rows = [
            [int(i == v) - int(j == v) for i, j in [(t, s)] + arcs] for v in range(1, n)
        ]
        # Incidence + box bounds is TU. If some edge has constant width
        # or two edges coincide on all 0/1 flows, no strictly interior flow
        # with all distinct widths exists.
        columns = [0] * len(edges)
        nf = 0
        support = [[(i - 1, v) for i, v in enumerate(row) if i and v] for row in rows]
        for f in range(1 << len(edges)):
            if all(
                row[0] + sum(v * ((f >> i) & 1) for i, v in nz) == 0
                for row, nz in zip(rows, support)
            ):
                for i in range(len(edges)):
                    columns[i] |= ((f >> i) & 1) << nf
                nf += 1
        if len(set(columns + [0, (1 << nf) - 1])) == len(edges) + 2:
            yield arcs, rows, [(1 << nf) - 1] + columns


def reindex(a):
    # Label indices increase only within equal-residue groups. Account for
    # every way distinct real widths can be assigned to those positions.
    groups = [[i for i, x in enumerate(a) if x == v] for v in sorted(set(a))]
    for pieces in product(*(permutations(group) for group in groups)):
        yield (0,) + tuple(i + 1 for part in pieces for i in part)


def triangular(rows, order):
    matrix = [[row[i] for i in order] for row in rows]
    rank = 0
    result = [(0,) * len(order)] * (len(order) - 1)
    pivots = []
    for j in reversed(range(1, len(order))):
        for i in range(rank, len(matrix)):
            if matrix[i][j]:
                matrix[rank], matrix[i] = matrix[i], matrix[rank]
                pivot = matrix[rank][j]
                assert abs(pivot) == 1
                matrix[rank] = [v * pivot for v in matrix[rank]]
                for h in range(len(matrix)):
                    if h != rank and matrix[h][j]:
                        row = matrix[h]
                        matrix[h] = [x - row[j] * y for x, y in zip(row, matrix[rank])]
                pivots.append(j)
                rank += 1
                break
    assert rank == len(matrix)
    for j, row in zip(pivots, matrix):
        result[j - 1] = tuple(row)
    return tuple(result)


def rules(p, r):
    assert r < p
    systems = defaultdict(dict)
    for n, s, t, edges in quotients(r):
        zs = list(residuals(p, n, s, t, edges))
        if not zs:
            continue
        for arcs, rows, witness in orientations(n, s, t, edges):
            for z in zs:
                a = [(z[j] - z[i]) % p for i, j in arcs]
                key = tuple(sorted(a))
                for order in reindex(a):
                    matrix = triangular(rows, order)
                    numbers = tuple(p * witness[i] for i in order)
                    systems[key].setdefault(matrix, numbers)
    return systems


def braced(items):
    return "{" + ",".join(map(str, items)) + "}"


def emit(out, tests, p, r):
    systems = rules(p, r)
    print(f"template<> struct Table<{p}, {r}> {{", file=out)
    print(f"  struct System {{ int a[{r}]; int coeff[{r}][{r + 1}]; }};", file=out)
    print("  inline static constexpr System rules[] = {", file=out)
    for residues in sorted(systems):
        for matrix in sorted(systems[residues]):
            numbers = systems[residues][matrix]
            assert len(set(numbers)) == r + 1
            assert all(0 < x < numbers[0] for x in numbers[1:])
            assert (r + 1) * numbers[0] < 2**63
            for row in matrix:
                assert all(abs(v) <= 1 for v in row)
                assert sum(x * v for x, v in zip(numbers, row)) == 0
            print(p, r, numbers[0], p + 1, *numbers[1:], *residues, file=tests)
            print(
                "  " + braced([braced(residues), braced(map(braced, matrix))]) + ",",
                file=out,
            )
    print("  };\n};", file=out)
    print(
        "p =",
        p,
        "r =",
        r,
        "signatures =",
        len(systems),
        "systems =",
        sum(map(len, systems.values())),
    )


if __name__ == "__main__":
    with (
        Path("exceptional_data.hpp").open("w") as out,
        Path("witness.txt").open("w") as tests,
    ):
        print("// Generated by contract.py. Rows use (W, w0, ..., w_{r-1}).", file=out)
        print("#pragma once\nnamespace exceptional_detail {", file=out)
        print("template<int P, int R> struct Table;", file=out)
        for p, r in [(11, 5), (11, 6), (13, 5), (11, 7)]:
            emit(out, tests, p, r)
        print("}", file=out)
