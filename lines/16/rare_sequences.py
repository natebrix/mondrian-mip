"""Projected column signatures for k = p+r, p>r, p|W."""

from collections import Counter
from functools import lru_cache
from itertools import combinations, combinations_with_replacement


def basis(rows, p):
    out = {}
    for row in rows:
        for i, r in out.items():
            if row[i]:
                row = [(a - row[i] * b) % p for a, b in zip(row, r)]
        for i, a in enumerate(row):
            if a:
                out[i] = [(pow(a, -1, p) * b) % p for b in row]
                break
    return out


def signatures(r, p):
    ans = {}
    full = (1 << r) - 1
    row = {m: [1] + [(m >> i) & 1 for i in range(r)] for m in range(1, 1 << r)}
    for al in combinations_with_replacement(range(1, p), r):
        masks = [
            m for m in row if sum(a for i, a in enumerate(al) if m >> i & 1) % p == 1
        ]
        if not any(not (a & b) for a, b in combinations(masks, 2)):
            continue
        if any(not any(m >> i & 1 for m in masks) for i in range(r)):
            continue
        if any(
            not any((m >> i ^ m >> j) & 1 for m in masks)
            for i, j in combinations(range(r), 2)
        ):
            continue
        de = [1] + [pow(r * a, -1, p) for a in al]

        def spans(ms, de=de):
            return len(basis([row[m] for m in ms], p)) == len(
                basis([row[m] for m in ms] + [de], p)
            )

        if not spans(masks):
            continue

        @lru_cache(None)
        def search(order, started, ended, masks=tuple(masks)):
            if (
                started == full
                and not (order[-1] & order[0])
                and len({tuple(m >> i & 1 for m in order) for i in range(r)}) == r
                and spans(order)
            ):
                return order
            if len(order) == r:
                return None
            for m in masks:
                if (m & ended) or (order and m == order[-1]):
                    continue
                seq = search(order + (m,), started | m, ended | (started & ~m))
                if seq:
                    return seq
            return None

        seq = search((), 0, 0)
        if seq:
            ans[al] = seq
    return ans


if __name__ == "__main__":
    for r, p in ((4, 11), (5, 11), (6, 11)):
        result = signatures(r, p)
        print(r, p, len(result), Counter(map(len, result.values())), flush=True)
        if r <= 5:
            for a, seq in result.items():
                print(a, seq, flush=True)
