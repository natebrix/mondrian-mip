"""Count primitive 17,18,19 board orbits, sample candidate widths."""

import sys
from functools import lru_cache
from itertools import product
from math import factorial, prod
from random import Random
from time import process_time


def val(z, p):
    t = 0
    while z % p == 0:
        z //= p
        t += 1
    return t


@lru_cache(None)
def profiles(k, p, x, y):
    a = x + y - val(k, p)
    if a < 0:
        return ()

    @lru_cache(None)
    def support(t, used):
        n = []
        if t == a:
            return ((k - used,),)
        for j in range(used + 1, k):
            if t < x and not 3 <= j <= k - 2:
                continue
            for z in range(t + 1, a + 1):
                if z > a - y and not 3 <= k - j <= k - 2:
                    continue
                if min(z, x) - t > val(j, p):
                    continue
                if z - max(t, a - y) > val(k - j, p):
                    continue
                for seq in support(z, j):
                    n.append((j - used,) + ((0,) * (z - t - 1)) + seq)
        return tuple(n)

    return support(0, 0)


def count(k):
    groups = []
    for p in [2, 3, 5, 7, 11, 13, 17, 19]:
        if p > k:
            continue
        limit = val(factorial(k), p)
        opts = [
            (x, y)
            for x, y in product(range(limit + 1), repeat=2)
            if profiles(k, p, x, y)
        ]
        groups.append((p, opts))
        print(
            k,
            p,
            len(opts),
            max(x + y for x, y in opts),
            max(len(profiles(k, p, x, y)) for x, y in opts),
        )
        if p == 7 and k == 19:
            for x, y in opts:
                print("  ", x, y, profiles(k, p, x, y))
    total = prod(len(o) for p, o in groups)
    fixed = prod(sum(x == y for x, y in o) for p, o in groups)
    print(
        "orbits",
        k,
        (total + fixed) // 2,
        "fixed",
        fixed,
        "maxWH",
        prod(p ** max(x + y for x, y in o) for p, o in groups),
    )
    # Every area divides the product of the prime-wise maxima. Every
    # admissible non-spanning width lies in (W/k,W). Bound the size of
    # the domain before even the first label filter, for every board.
    divisors = [1]
    for p, options in groups:
        exponent = max(x + y for x, y in options) - val(k, p)
        divisors = [d * p**i for d in divisors for i in range(exponent + 1)]
    divisors.sort()
    lo = largest = 0
    for hi, d in enumerate(divisors):
        while k * divisors[lo] <= d:
            lo += 1
        largest = max(largest, hi - lo + 1)
    print("area divisors", len(divisors), "label capacity bound", largest)
    return groups


def board(groups, k, g):
    dims = []
    W = H = 1
    for p, opts in groups:
        x, y = g.choice(opts)
        W *= p**x
        H *= p**y
        dims.append((p, x, y, x + y - val(k, p)))
    if W < H:
        W, H = H, W
        dims = [(p, y, x, a) for p, x, y, a in dims]
    return W, H, dims


def labels(W, H, dims, k):
    vals = [1]
    for p, x, y, a in sorted(dims, reverse=True):
        if a:
            vals = [
                w * f for f in (p**u for u in range(a + 1)) for w in vals if w * f < W
            ]
    A = W * H // k
    return [w for w in vals if A // w < H]


def pair17(W, H, X, k):
    p = 17
    if W % p and H % p:
        return X
    A = W * H // k
    w, h = (H, W) if W % p else (W, H)
    pool = {x if W % p == 0 else A // x: x for x in X}
    keep = {
        pool[x]
        for x in pool
        if x % p == 0 and (A // x - h) % p == 0 and w - x in pool and 2 * x != w
    }
    if not keep:
        return []
    return [z for z in X if z in keep or (z if W % p == 0 else A // z) % p != 0]


def trim(k, dims, labels):
    while True:
        old = len(labels)
        for p, x, y, a in dims:
            if not a:
                continue
            have = [0] * (a + 1)
            ids = []
            for w in labels:
                t = val(w, p)
                ids.append(t)
                have[t] += 1
            possible = [False] * (a + 1)
            for q in profiles(k, p, x, y):
                if all(u <= v for u, v in zip(q, have)):
                    for t, u in enumerate(q):
                        if u:
                            possible[t] = True
            if not all(possible):
                labels = [w for w, t in zip(labels, ids) if possible[t]]
            if len(labels) < k:
                return []
        if len(labels) == old:
            return labels


def sample(k, groups, n):
    g = Random(1900 + k)
    raw = []
    post = []
    after = []
    over = []
    indiv = []
    for _ in range(n):
        W, H, dims = board(groups, k, g)
        X = labels(W, H, dims, k)
        if len(X) < k:
            continue
        raw.append(len(X))
        if k == 19:
            X = pair17(W, H, X, k)
        if len(X) < k:
            continue
        post.append(len(X))
        X = trim(k, dims, X)
        if len(X) < k:
            continue
        after.append(len(X))
        if len(X) > 1024:
            over.append((len(X), W, H))
        if W % 11 == 0 or H % 11 == 0:
            A = W * H // k
            indiv.append(sum((z if W % 11 == 0 else A // z) % 11 == 0 for z in X))
    for key, M in [
        ("raw", raw),
        ("post17", post),
        ("profiles", after),
        ("11-exceptional", indiv),
    ]:
        M.sort()
        print(
            k,
            key,
            "of",
            n,
            "survived",
            len(M),
            "p50 p90 p99 max",
            *[M[int(q * (len(M) - 1))] for q in [0.5, 0.9, 0.99, 1]],
            "over1024",
            sum(r > 1024 for r in M),
        )
    if over:
        print("max board", max(over))


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
    for k in (17, 18, 19):
        groups = count(k)
        if k >= 18:
            sample(k, groups, n)
    print("seconds", round(process_time(), 3))
