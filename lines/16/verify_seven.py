"""Finite identity check for the seven-edge unit cohort, independent of the board."""

from collections import Counter
from itertools import combinations, product


def systems():
    # For seven edges, every vertex has degree >=2. If there are seven
    # vertices the connected graph is exactly a cycle. Six or five vertices
    # leave very few possibilities. Four is too few for a simple graph.
    for n in (5, 6, 7):
        collection = (
            [tuple((i, (i + 1) % 7) for i in range(7))]
            if n == 7
            else combinations(combinations(range(n), 2), 7)
        )
        for E in collection:
            degree = [sum(i in edge for edge in E) for i in range(n)]
            if min(degree) < 2 or degree != sorted(degree, reverse=True):
                continue
            for potential in product(range(7), repeat=n - 2):
                x = [0, *potential]
                x.insert(E[0][1], 1)  # fix nonzero affine gauge
                if any(x[a] == x[b] for a, b in E):
                    continue
                current = [pow(x[b] - x[a], -1, 7) for a, b in E]
                f = [0] * n
                for (a, b), d in zip(E, current):
                    f[a] += d
                    f[b] -= d
                if all(t % 7 == 0 for t in f):
                    yield n, E, current


def signed_sums(n, E, current, u):
    out = [[], [], [], []]
    for (a, b), d in zip(E, current):
        c = (u * d) % 7
        if c > 3:
            a, b = b, a
            c = 7 - c
        out[c].append((a, b))
    return out[1:]


def form(n, terms):
    row = [0] * n
    for factor, arcs in terms:
        for a, b in arcs:
            row[a] -= factor
            row[b] += factor
    return tuple(row)


def classify(n, E, current):
    for u in range(1, 4):
        a, b, c = signed_sums(n, E, current, u)
        size = len(a), len(b), len(c)

        def zero(*terms):
            return not any(form(n, terms))

        if size == (7, 0, 0) and zero((1, a)):
            return "C7"
        if size == (6, 1, 0) and zero((1, a), (2, b)):
            return "six-one"
        if size == (4, 1, 2) and zero((1, a), (-1, b)) and zero((1, a), (1, c)):
            return "four-one-two"
        if (
            size == (4, 3, 0)
            and zero((1, a), (2, b))
            and any(zero((1, pair), (1, b)) for pair in combinations(a, 2))
        ):
            return "theta-223"
        if (
            size == (6, 0, 1)
            and zero((1, a), (3, c))
            and all(
                any(j != i and zero((1, [y, z]), (1, c)) for j, z in enumerate(a))
                for i, y in enumerate(a)
            )
        ):
            return "theta-1222"
    raise ArithmeticError((n, E, current))


if __name__ == "__main__":
    records = Counter(classify(n, E, c) for n, E, c in systems())
    print(records)
    assert len(records) == 5
