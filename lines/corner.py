"""Cross-axis necessary cuts for width-selector MILPs.

This module operates on candidate shape labels, not layouts. It needs only
the integer board dimensions and positive integer tile dimensions. The test
uses the mixed finite-difference identity in corner.md.
"""

from functools import lru_cache
from itertools import product


@lru_cache(maxsize=32768)
def supported(q, r, labels):
    """Return the bit mask of labels with an orthogonal pair of witnesses.

    labels contains ordered pairs (w % q, h % r). At least one of q | W or
    r | H must hold. Supporting all labels cannot certify feasibility.
    """
    m = len(labels)
    if m < 2:
        return 0
    widths, heights = zip(*labels)
    if m == 2:
        a, b = widths
        c, d = heights
        return 3 if any((a - s * b) % q == (c + s * d) % r == 0 for s in (-1, 1)) else 0

    # A tile-specific signed incidence vector can be negated as needed.
    # Store one sign per line and use bit masks to compare their dot product.
    def signed(dimensions, modulus):
        vectors = []
        for signs in product((-1, 0, 1), repeat=m):
            if next((t for t in signs if t), 0) != 1:
                continue
            if sum(t * d for t, d in zip(signs, dimensions)) % modulus:
                continue
            positive = sum(1 << j for j, t in enumerate(signs) if t == 1)
            negative = sum(1 << j for j, t in enumerate(signs) if t == -1)
            vectors.append((positive | negative, positive))
        return vectors

    covered = 0
    a = signed(widths, q)
    b = signed(heights, r)
    for mask, positive in a:
        for other, sign in b:
            shared = mask & other
            if (
                shared & ~covered
                and 2 * ((positive ^ sign) & shared).bit_count() == shared.bit_count()
            ):
                covered |= shared
                if covered == (1 << m) - 1:
                    return covered
    return covered


def possible(q, r, labels):
    """Test whether each selected label is supported."""
    return supported(q, r, labels) == (1 << len(labels)) - 1


def moduli(k, A):
    """Prime powers up to and including the valuations of A."""
    powers = []
    for p in range(2, k + 1):
        if A % p:
            continue
        power = 1
        while A % p == 0:
            A //= p
            power *= p
            powers.append(power)
    return powers


def projections(W, H, k, widths, max_pool=6):
    """Generate (joint candidate indices, admissible masks) for small pools.

    Masks are relative to the index tuple, least-significant bit first.
    The caller may encode a table by one continuous weight per feasible mask,
    weights summing to one, with binary label marginals.
    """
    if k < 2 or W <= 0 or H <= 0 or W * H % k or max_pool < 1:
        raise ValueError("Invalid positive board, tile count or pool limit")
    A = W * H // k
    if any(w <= 0 or A % w for w in widths):
        raise ValueError("Widths must be positive divisors of the common area")
    powers = moduli(k, A)
    heights = [A // w for w in widths]
    tables = {}
    for q, r in product(powers, repeat=2):
        if W % q and H % r:
            continue
        ids = tuple(
            i for i, (w, h) in enumerate(zip(widths, heights)) if w % q and h % r
        )
        if not (1 <= len(ids) <= max_pool):
            continue
        pairs = [(widths[i] % q, heights[i] % r) for i in ids]
        old = tables.get(ids, range(1 << len(ids)))
        tables[ids] = [
            mask
            for mask in old
            if possible(
                q, r, tuple(sorted(v for j, v in enumerate(pairs) if mask & (1 << j)))
            )
        ]
    yield from tables.items()


def forbidden_cubes(count, masks):
    """Return minimal conflicts as (present_bits, absent_bits), one per clause."""
    full = (1 << len(masks)) - 1
    domains = [
        sum(1 << j for j, m in enumerate(masks) if (m >> i) & 1) for i in range(count)
    ]

    def visit(start, pool, present, absent, dropped):
        # dropped contains the surviving pools if one previous literal
        # were removed. If any of those is empty this conflict is redundant.
        if not all(dropped):
            return
        if not pool:
            yield present, absent
            return
        for i in range(start, count):
            for active in (False, True):
                domain = domains[i] if active else full ^ domains[i]
                bit = 1 << i
                yield from visit(
                    i + 1,
                    pool & domain,
                    present | bit if active else present,
                    absent if active else absent | bit,
                    [p & domain for p in dropped] + [pool],
                )

    yield from visit(0, full, 0, 0, [])


def cuts(W, H, k, widths, max_pool=6):
    """Yield (positive indices, negative indices, upper) for 0-1 selectors.

    Add sum(x[i] for i in positive) - sum(x[i] for i in negative) <= upper.
    These inequalities cut exactly the forbidden masks on binary choices.
    """
    seen = set()
    for ids, masks in projections(W, H, k, widths, max_pool):
        for p, n in forbidden_cubes(len(ids), masks):
            pos = tuple(i for j, i in enumerate(ids) if p & (1 << j))
            neg = tuple(i for j, i in enumerate(ids) if n & (1 << j))
            row = (pos, neg, len(pos) - 1)
            if row not in seen:
                seen.add(row)
                yield row


def separate(W, H, k, widths, chosen, max_selected=7):
    """Yield violated signed-incidence clauses for a binary label choice.

    The selected intersection can be small even when the full candidate pool
    is huge. If i has no support within that intersection, any completion
    selecting i must select at least one label from outside the intersection.
    """
    if k < 2 or W <= 0 or H <= 0 or W * H % k or max_selected < 1:
        raise ValueError("Invalid positive board, tile count or limit")
    A = W * H // k
    if any(w <= 0 or A % w for w in widths):
        raise ValueError("Widths must divide the common area")
    powers = moduli(k, A)
    heights = [A // w for w in widths]
    chosen = sorted(set(chosen))
    if any(i < 0 or i >= len(widths) for i in chosen):
        raise ValueError("Unknown label")
    seen = set()
    for q, r in product(powers, repeat=2):
        if W % q and H % r:
            continue
        ids = tuple(i for i in chosen if widths[i] % q and heights[i] % r)
        if not 1 <= len(ids) <= max_selected:
            continue
        labels = tuple((widths[i] % q, heights[i] % r) for i in ids)
        support = supported(q, r, labels)
        if support == (1 << len(ids)) - 1:
            continue
        outside = tuple(
            i
            for i, (w, h) in enumerate(zip(widths, heights))
            if w % q and h % r and i not in ids
        )
        for j, i in enumerate(ids):
            if support & (1 << j):
                continue
            row = ((i,), outside, 0)
            if row not in seen:
                seen.add(row)
                yield row


def report(W, H, k, widths, max_pool):
    """Summarize local assignments, counted separately in each pool."""
    tables = list(projections(W, H, k, widths, max_pool))
    return {
        "board": [W, H],
        "k": k,
        "labels": len(widths),
        "pools": len(tables),
        "all_masks": sum(1 << len(ids) for ids, masks in tables),
        "after_singletons": sum((1 << len(ids)) - len(ids) for ids, masks in tables),
        "after_signed_test": sum(len(masks) for _, masks in tables),
        "cuts": len(list(cuts(W, H, k, widths, max_pool))),
    }


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-pool", type=int, default=7)
    args = parser.parse_args()
    for W, H, k in ((690, 504, 23), (4830, 360, 23), (16128, 13200, 24)):
        A = W * H // k
        dimensions = [d for d in range(W // k + 1, W) if A % d == 0]
        print(report(W, H, k, dimensions, args.max_pool))
