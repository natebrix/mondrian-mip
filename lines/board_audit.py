import sys
from math import factorial, prod
from pathlib import Path


def val(i, p):
    x = 0
    while i % p == 0:
        x += 1
        i //= p
    return x


def allowed(k, p, x, y):
    # Alternative to counts(): bottom-up reachability with state
    # (current width exponent, number of widths in prior bins).
    a = x + y - val(k, p)
    if a < 0:
        return False
    reachable = [set() for _ in range(a + 1)]
    reachable[0].add(0)
    for z in range(1, a + 1):
        for t in range(z):
            if not reachable[t]:
                continue
            for j in range(1, k):
                if j <= min(reachable[t]):
                    continue
                if t < x and not (3 <= j <= k - 2 and j % p ** (min(z, x) - t) == 0):
                    continue
                if z > a - y and not (
                    3 <= k - j <= k - 2 and (k - j) % p ** (z - max(t, a - y)) == 0
                ):
                    continue
                reachable[z].add(j)
    return bool(reachable[-1])


def count_boards(k):
    sizes = []
    squares = []
    for p in [2, 3, 5, 7, 11, 13, 17, 19, 23]:
        limit = val(factorial(k), p)
        pairs = [
            (x, y)
            for x in range(limit + 1)
            for y in range(limit + 1)
            if allowed(k, p, x, y)
        ]
        sizes.append(len(pairs))
        squares.append(sum(a == b for a, b in pairs))
    count = (prod(sizes) + prod(squares)) // 2
    return count


if __name__ == "__main__":
    if "--all" in sys.argv:
        for k in range(2, 24):
            print(k, count_boards(k))
    else:
        filename = "line13-run.txt" if "--thirteen" in sys.argv else "line-run.txt"
        for line in Path(__file__).with_name(filename).read_text().splitlines():
            if not line[0].isdigit():
                continue
            k, total = map(int, line.split()[:2])
            count = count_boards(k)
            if count != total:
                raise RuntimeError((k, count, total))
            print(k, count)
