"""Exact line-support presolve for a minimum-count Mondrian tiling.

Python integers encode sets. Each bit in a pattern names one width.
Each bit in a pattern pool names one pattern. Standalone, no solver needed.
"""

from itertools import combinations
from math import factorial


def bits(mask):
    """Yield the indices of the set bits, smallest first."""
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def dimensions(k):
    """All strict widths dividing the normalized area, in increasing order."""
    F = k * factorial(k - 2)
    remaining = F * F // k
    divisors = [1]
    for p in range(2, k + 1):
        if remaining % p:
            continue
        base = divisors.copy()
        power = 1
        while remaining % p == 0:
            remaining //= p
            power *= p
            divisors.extend(d * power for d in base if d * power < F)
    if remaining != 1:
        raise ArithmeticError("Incomplete area factorization")
    return sorted(d for d in divisors if F // k < d < F)


def line_patterns(D, F, limit, compatible):
    """Increasing distinct dimensions summing to F with bounded cardinality."""
    index = {d: i for i, d in enumerate(D)}

    def visit(slots, target, chosen, eligible):
        if target in index and (1 << index[target]) & eligible:
            yield chosen | (1 << index[target])
        if slots <= 1:
            return
        while eligible:
            b = eligible & -eligible
            i = b.bit_length() - 1
            if 2 * D[i] >= target:
                break
            eligible ^= b
            yield from visit(
                slots - 1, target - D[i], chosen | b, eligible & compatible[i]
            )

    if limit >= 2:
        yield from visit(limit, F, 0, (1 << len(D)) - 1)


def supports(k):
    """Return presolve statistics. False excludes a first solution at k.

    True leaves the case unresolved. Assumes the no-spanning reduction and
    the factorial grid and ratio bounds cited in the accompanying notes.
    """
    if k < 2 or k > 10:
        raise ValueError("Use the line presolver for 2 through 10")
    F = k * factorial(k - 2)
    D = dimensions(k)
    n = len(D)
    all_labels = (1 << n) - 1
    fac = factorial(k - 1)
    compatible = [
        sum(1 << j for j, y in enumerate(D) if x * fac % y == 0 and y * fac % x == 0)
        for x in D
    ]
    # Transpose the board to make the number of x coordinates no larger.
    cap = 2 * (k + 1) // 3 - 1
    rows = list(line_patterns(D, F, min(cap, (k + 3) // 2 - 1), compatible))
    # Heights are precisely D in reverse order since d -> M/d is an involution.
    cols = [
        sum(1 << (n - 1 - i) for i in bits(pattern))
        for pattern in line_patterns(D, F, cap, compatible)
    ]

    def pools(patterns):
        containing = [0] * n
        for idx, pattern in enumerate(patterns):
            for i in bits(pattern):
                containing[i] |= 1 << idx
        full = (1 << len(patterns)) - 1
        allowed = []
        for i in range(n):
            pool = full
            for j in bits(all_labels ^ compatible[i]):
                pool &= ~containing[j]
            allowed.append(pool)
        return containing, allowed, full

    def intersections(patterns, other):
        """Only opposite lines sharing exactly one tile can coexist."""
        result = []
        for pattern in patterns:
            seen = single = 0
            for i in bits(pattern):
                single = (single & ~other[i]) | (other[i] & ~seen)
                seen |= other[i]
            result.append(single)
        return result

    row_has, row_allowed, row_all = pools(rows)
    col_has, col_allowed, col_all = pools(cols)
    row_cross = intersections(rows, col_has)
    col_cross = intersections(cols, row_has)
    nodes = 0

    def final_test(known, row_pool, col_pool):
        # Each valid boundary pair uses disjoint labels. If all lines through
        # tile i also contain j, i cannot have greater perpendicular extent.
        for lines, pool, by_row in ((rows, row_pool, True), (cols, col_pool, False)):
            live = [lines[j] for j in bits(pool) if not (lines[j] & ~known)]
            if not any((a & b) == 0 for a, b in combinations(live, 2)):
                return False
            for i in bits(known):
                always = known
                for pattern in live:
                    if pattern & (1 << i):
                        always &= pattern
                smaller = (always >> (i + 1)) if by_row else (always & ((1 << i) - 1))
                if smaller:
                    return False
        return True

    def visit(covered_rows, covered_cols, row_pool, col_pool):
        nonlocal nodes
        nodes += 1
        if not row_pool or not col_pool:
            return False
        known = covered_rows | covered_cols
        spare = k - known.bit_count()
        if not spare and covered_rows == covered_cols:
            return final_test(known, row_pool, col_pool)
        # Choose one missing incidence with the smallest domain. If every
        # known label is covered in both axes, add one wholly new label.
        needs = [
            (False, row_pool & row_has[i]) for i in bits(covered_cols & ~covered_rows)
        ]
        needs += [
            (True, col_pool & col_has[i]) for i in bits(covered_rows & ~covered_cols)
        ]
        vertical, choices = (
            min(needs, key=lambda pair: pair[1].bit_count())
            if needs
            else (False, row_pool)
        )
        for j in bits(choices):
            pattern = (cols if vertical else rows)[j]
            new = pattern & ~known
            if (not new and not needs) or new.bit_count() > spare:
                continue
            rp = row_pool & col_cross[j] if vertical else row_pool
            cp = col_pool if vertical else col_pool & row_cross[j]
            for i in bits(new):
                rp &= row_allowed[i]
                cp &= col_allowed[i]
            if visit(
                covered_rows if vertical else covered_rows | pattern,
                covered_cols | pattern if vertical else covered_cols,
                rp,
                cp,
            ):
                return True
        return False

    possible = n >= k and visit(0, 0, row_all, col_all)
    return {
        "k": k,
        "widths": n,
        "rows": len(rows),
        "columns": len(cols),
        "nodes": nodes,
        "possible": possible,
    }


if __name__ == "__main__":
    for count in range(2, 11):
        print(supports(count), flush=True)
