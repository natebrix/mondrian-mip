"""Check the board and mask sizes without the census generator."""

from bisect import bisect_left
from itertools import pairwise, product
from math import factorial, prod


def val(i, p):
    x = 0
    while i % p == 0:
        i //= p
        x += 1
    return x


def reachable(k, p, x, y):
    # A transition consumes one nonempty bin, ending at an allowed cumulative
    # count j. Reachability at the last occupied exponent suffices, since every
    # preceding j is less than k.
    a = x + y - val(k, p)
    if a < 0:
        return False
    prior = [set() for _ in range(a + 1)]
    prior[0].add(0)
    for z in range(1, a + 1):
        for t in range(z):
            if not prior[t]:
                continue
            for j in range(min(prior[t]) + 1, k):
                if t < x and not (3 <= j <= k - 2 and j % p ** (min(z, x) - t) == 0):
                    continue
                if z > a - y and not (
                    3 <= k - j <= k - 2 and (k - j) % p ** (z - max(t, a - y)) == 0
                ):
                    continue
                prior[z].add(j)
    return bool(prior[-1])


def short_profiles(k, p, x, y):
    # Only needed for the 5- and 7-adic cases. Directly test all vectors.
    a = x + y - val(k, p)
    found = set()
    for prefix in product(range(k), repeat=a):
        q = prefix + (k - sum(prefix),)
        if min(q[0], q[-1]) <= 0:
            continue
        occupied = [t for t, c in enumerate(q) if c]
        for t, z in pairwise(occupied):
            j = sum(q[:z])
            if t < x and not (3 <= j <= k - 2 and j % p ** (min(z, x) - t) == 0):
                break
            if z > a - y and not (
                3 <= k - j <= k - 2 and (k - j) % p ** (z - max(t, a - y)) == 0
            ):
                break
        else:
            found.add(q)
    return found


def audit():
    k = 18
    sizes, squares, factors = [], [], []
    print("prime pairs max_board_exponent_sum")
    for p in [2, 3, 5, 7, 11, 13, 17]:
        limit = val(factorial(k), p)
        pairs = [
            (x, y)
            for x in range(limit + 1)
            for y in range(limit + 1)
            if reachable(k, p, x, y)
        ]
        largest = max(x + y for x, y in pairs)
        print(p, len(pairs), largest)
        sizes.append(len(pairs))
        squares.append(sum(a == b for a, b in pairs))
        factors.append([p**e for e in range(largest - val(k, p) + 1)])
    count = (prod(sizes) + prod(squares)) // 2
    if (count, prod(squares)) != (1066008, 96):
        raise RuntimeError("unexpected transpose count")
    print("boards", count, "squares", prod(squares))

    divisors = sorted(map(prod, product(*factors)))
    cap = max(bisect_left(divisors, k * x) - i for i, x in enumerate(divisors))
    if (divisors[-1] * k, cap) != (188305108992000, 1155):
        raise RuntimeError("unexpected capacity")
    print("max board area", divisors[-1] * k, "max labels", cap)

    for (p, x, y), expected in {
        (5, 3, 0): {(5, 5, 5, 3)},
        (7, 1, 0): {(7, 11), (14, 4)},
        (7, 2, 0): {(7, 7, 4)},
        (7, 1, 1): {(7, 4, 7)},
    }.items():
        if short_profiles(k, p, x, y) != expected:
            raise RuntimeError("unexpected short profile")
    print("short profiles verified")


if __name__ == "__main__":
    audit()
