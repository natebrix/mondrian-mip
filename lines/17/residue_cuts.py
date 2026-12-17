"""Exact residue-count audit for three, five or seven width units.

Run with Python 3.10+ and no packages. Only residue multiplicities
are considered. No geometric layouts or planar graphs are generated.
"""

from collections import Counter
from itertools import combinations, product


def canonical(p, counts):
    """Normalize endpoint residues by translation and nonzero scaling."""

    def form(a, b):
        def pair(i, j):
            return tuple(sorted(((a * i + b) % p, (a * j + b) % p)))

        pairs = tuple(sorted((*pair(i, j), n) for i, j, n in counts))
        profile = Counter()
        for i, j, n in pairs:
            profile[min(j - i, p - j + i)] += n
        return tuple(-profile[i] for i in range(1, p // 2 + 1)), pairs

    return min(form(a, b) for a in range(1, p) for b in range(p))[1]


def tables(p):
    """List all pair-count tables consistent with the modular balance."""
    # There must be an occupied pair. Normalize its residues to 0 and 1.
    # The exact cut bound implies at most floor(2p/3) active residues.
    result = set()
    for m in range(2, 2 * p // 3 + 1):
        for tail in combinations(range(2, p), m - 2):
            residues = (0, 1, *tail)
            pairs = tuple(combinations(residues, 2))
            for numbers in product(range(p + 1), repeat=len(pairs) - 1):
                n = p - sum(numbers)
                if n < 1:
                    continue
                counts = [(i, j, c) for (i, j), c in zip(pairs, (n, *numbers)) if c]
                if {a for i, j, c in counts for a in (i, j)} != set(residues):
                    continue
                if not all(
                    sum(c for i, j, c in counts if (i in S) != (j in S)) not in (1, 2)
                    for r in range(1, m // 2 + 1)
                    for S in combinations(residues, r)
                ):
                    continue
                if not all(
                    sum(
                        c * ((a == i) - (a == j)) * pow(j - i, -1, p)
                        for i, j, c in counts
                    )
                    % p
                    == 0
                    for a in residues
                ):
                    continue
                result.add(canonical(p, counts))
    return result


def potential(p, counts, coefficients):
    """Check the stated linear identity by exact differences of a potential."""
    values = {0: 0}
    for _ in range(p):
        for i, j, n in counts:
            if i in values:
                t = min(j - i, p + i - j)
                step = coefficients[t - 1] * (1 if t == j - i else -1)
                if values.setdefault(j, values[i] + step) != values[i] + step:
                    return False
    return all(i in values and j in values for i, j, n in counts)


def audit(p):
    found = set()
    for counts in sorted(tables(p)):
        profile = Counter()
        degree = Counter()
        for i, j, n in counts:
            profile[min(j - i, p - j + i)] += n
            degree[i] += n
            degree[j] += n
        # The hub can be any one residue under this affine normalization.
        # All other endpoint coordinates have degree at least 3 and no
        # repeated pair of actual coordinates is possible.
        hub = any(
            all(
                a in (i, j) or n <= (degree[i] // 3) * (degree[j] // 3)
                for i, j, n in counts
            )
            for a in degree
        )
        c = tuple(profile[i] for i in range(1, p // 2 + 1))
        if c == (4, 1, 2):
            identities = [(1, -1, 0), (0, 1, 1)]
        else:
            identities = [tuple(i if profile[i] else 0 for i in range(1, p // 2 + 1))]
        if not all(potential(p, counts, v) for v in identities):
            raise ValueError((p, counts, identities))
        found.add((c, hub))
        print(p, counts, c, identities, "hub possible" if hub else "hub excluded")
    return found


if __name__ == "__main__":
    expected = {
        3: {((3,), True)},
        5: {((5, 0), True), ((4, 1), True)},
        7: {
            ((7, 0, 0), True),
            ((6, 1, 0), True),
            ((4, 1, 2), True),
            ((4, 1, 2), False),
            ((4, 3, 0), False),
            ((6, 0, 1), False),
        },
    }
    for p, rows in expected.items():
        if audit(p) != rows:
            raise ValueError(p)
