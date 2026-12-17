"""Generate valid width-residue histogram rows for large primes p<k<2p.

The assumptions and proof are in README.md. No planarity test or enumeration of
plane embeddings is involved. The relaxation groups all seam endpoints that
coincide in the finite field. Output includes all histograms admissible for the
case where p divides the primitive area and the primitive width is a p-unit.
"""

from functools import lru_cache
from itertools import combinations, combinations_with_replacement
from math import isqrt


@lru_cache(maxsize=48)
def histograms(k, p):
    if not p < k < 2 * p or p < 2 or any(p % d == 0 for d in range(2, isqrt(p) + 1)):
        raise ValueError("expected a prime k/2 < p < k")
    low = k - p
    N = min(p, 2 * (low + 1) // 3)
    found = set()
    inverses = [0] + [pow(i, -1, p) for i in range(1, p)]

    for n in range(2, N + 1):
        for more in combinations(range(2, p), n - 2):
            if more > tuple(sorted((1 - x) % p for x in more)):
                continue
            x = (0, 1) + more
            _search(x, inverses, k, p, low, found)
    return tuple(sorted(found))


def _search(x, inverses, k, p, low, found):
    n = len(x)
    C = [[inverses[(x[i] - x[j]) % p] for j in range(n)] for i in range(n)]
    # counts include the marked edge for degree and connectivity
    M = [[0] * n for _ in range(n)]
    M[0][1] = M[1][0] = 1
    need = [-k, k] + [0] * (n - 2)
    degree = [1, 1] + [0] * (n - 2)

    def visit(i, remaining):
        if i == n - 1:
            if remaining or need[i] % p or degree[i] < 3:
                return
            # Parallel edges outside the high-edge residue require
            # separate underlying vertices. Each consumes >=3 stubs.
            hub = set(range(n))
            for a, b in combinations(range(n), 2):
                if M[a][b] > (degree[a] // 3) * (degree[b] // 3):
                    hub.intersection_update((a, b))
                    if not hub:
                        return
            # Every quotient cut uses at least three edges including
            # the marked edge. Singletons already passed degree tests.
            for size in range(2, n // 2 + 1):
                for cut in combinations(range(n), size):
                    if (
                        sum(degree[a] for a in cut)
                        - 2 * sum(M[a][b] for a, b in combinations(cut, 2))
                        < 3
                    ):
                        return
            hist = [0] * (p // 2)
            for a, b in combinations(range(n), 2):
                d = x[b] - x[a]
                hist[min(d, p - d) - 1] += M[a][b]
            hist[0] -= 1
            found.add(tuple(hist))
            return
        lo = max(0, 3 - degree[i])
        hi = min(
            remaining,
            2 * remaining - sum(max(0, 3 - d) for d in degree[i + 1 :]),
        )
        if hi < lo:
            return
        for count in range(lo, hi + 1):
            for js in combinations_with_replacement(range(i + 1, n), count):
                if (sum(C[i][j] for j in js) - need[i]) % p:
                    continue
                for j in js:
                    M[i][j] += 1
                    degree[j] += 1
                    need[j] += C[i][j]
                degree[i] += count
                visit(i + 1, remaining - count)
                degree[i] -= count
                for j in js:
                    M[i][j] -= 1
                    degree[j] -= 1
                    need[j] -= C[i][j]

    visit(0, low)


def _mag(r, p):
    return min(r % p, (-r) % p)


def _reciprocal_hist(hist, k, p):
    result = [0] * len(hist)
    for d, c in enumerate(hist, 1):
        result[_mag(pow(k * d, -1, p), p) - 1] = c
    return tuple(result)


def add_cuts(k, F, B, pairs, var, row, exact, primes=None):
    """Attach large-prime residue tables to a nonspanning equal-area MILP.

    Arguments are compatible with strong.build. Each item of pairs contains
    (width_digits,height_digits), least significant digit first. The F by F
    board must have common area F*F/k. The exact callback only reconstructs
    witness values to validate the cuts, never affecting constraint generation.
    """
    if F * F % k:
        raise ValueError("nonintegral tile area")
    pairs = list(pairs)
    if len(pairs) != k:
        raise ValueError("wrong tile count")
    if primes is None:
        primes = [
            p
            for p in range(k // 2 + 1, k)
            if F % p == 0
            and F % (p * p) != 0
            and all(p % z for z in range(2, isqrt(p) + 1))
        ]
    sizes = {}
    for p in primes:
        if F % p or F % (p * p) == 0:
            raise ValueError("expected p dividing F exactly once")
        table = histograms(k, p)
        sizes[p] = len(table)
        P = p * p
        unit = F // p
        inv = pow(unit, -1, p)
        # If a width vanishes mod p^2 then the high block is in x. The
        # y-active case permutes low magnitudes r -> |1/(kr)| mod p.
        xhigh = []
        yhigh = []
        ancil = [[] for _ in range(p // 2)]
        observed = [0] * (p // 2)
        has_x = has_y = False
        for width, height in pairs:
            w, h = exact(width), exact(height)
            xu = w % P == 0 and h % p != 0
            yu = h % P == 0 and w % p != 0
            has_x |= xu
            has_y |= yu
            u, v = var(int(xu)), var(int(yu))
            xhigh.append(u)
            yhigh.append(v)
            signed_w = (w // p * inv) % p
            residues = [
                var(int(not xu and not yu and signed_w == r)) for r in range(1, p)
            ]
            row([(idx, 1) for idx in [u, v, *residues]], 1)
            for r, idx in enumerate(residues, 1):
                ancil[_mag(r, p) - 1].append(idx)
            if not xu and not yu and signed_w:
                observed[_mag(signed_w, p) - 1] += 1
            for digits, free, other, vertical in [
                (width, v, yu, False),
                (height, u, xu, True),
            ]:
                weights = [pow(B, j, P) for j in range(len(digits))]
                # Use base-B digits solely to form a linear congruence.
                # exact() can read a single digit by treating it as a number.
                total = sum(a * exact([z]) for a, z in zip(weights, digits))
                quotient = var(total // P, (B - 1) * len(digits))
                leftover = var(total % P if other else 0, P - 1)
                row([(leftover, 1), (free, 1 - P)], 1 - P, 0)
                terms = list(zip(digits, weights))
                terms.extend([(quotient, -P), (leftover, -1)])
                for r, idx in enumerate(residues, 1):
                    d = pow(k * r, -1, p) if vertical else r
                    terms.append((idx, -p * ((unit * d) % p)))
                row(terms, 0)
        flags = []
        for high, is_x, active in [(xhigh, True, has_x), (yhigh, False, has_y)]:
            modes = []
            for hist in table:
                transformed = hist if is_x else _reciprocal_hist(hist, k, p)
                z = var(int(active and tuple(observed) == transformed))
                modes.append(z)
                flags.append((z, transformed))
            row([(idx, 1) for idx in high] + [(z, -p) for z in modes], 0)
        row([(z, 1) for z, hist in flags], 0, 1)
        for j, category in enumerate(ancil):
            terms = [(idx, 1) for idx in category]
            terms.extend((z, -hist[j]) for z, hist in flags if hist[j])
            row(terms, 0, k)
    return sizes


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("k", type=int)
    args = p.parse_args()
    k = args.k
    for prime in range(k // 2 + 1, k):
        if all(prime % z for z in range(2, isqrt(prime) + 1)):
            T = histograms(k, prime)
            print(k, prime, len(T))
