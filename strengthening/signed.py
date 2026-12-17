"""Signed large-prime histograms and wall cuts for strong.build.

add_cuts accepts the existing seven callback arguments, plus optionally
the exact boundary indicators as the eighth argument. See SIGNED.md.
"""

from collections import Counter
from functools import lru_cache
from math import isqrt

if __package__:
    from .quotients import cases
else:
    from quotients import cases


@lru_cache(maxsize=32)
def signatures(k, p, walls=True):
    """Sorted tuples (all unit widths, first wall, second wall) modulo p.

    The first wall is the shorter of the outsider walls (break ties
    lexicographically). The second is empty if only one wall is forced.
    """
    if not k // 2 < p <= k - 2 or any(p % d == 0 for d in range(2, isqrt(p) + 1)):
        raise ValueError("expected prime k/2 < p <= k-2")
    table = set()
    for d in cases(k, p, Counter()):
        lengths = d["residues"]
        forced = []
        if walls:
            for v in (d["source"], d["sink"]):
                if v != d["center"]:
                    forced.append(
                        tuple(
                            sorted(
                                r for edge, r in zip(d["arcs"], lengths) if v in edge
                            )
                        )
                    )
            forced.sort(key=lambda w: (len(w), w))
        forced.extend([()] * (2 - len(forced)))
        table.add((tuple(sorted(lengths)), *forced))
    return tuple(sorted(table))


def _as_width(signature, k, p, axis):
    if axis == 0:
        return signature
    return tuple(tuple(sorted(pow(k * r, -1, p) for r in a)) for a in signature)


def _read_classes(k, p, F, B, pairs, var, row, exact):
    """Classify each tile by v_p(width/F) = +1, -1 or a signed unit."""
    modulus = p * p
    scale = (F // p) % p
    invert_scale = pow(scale, -1, p)
    high = [[], []]
    units = []
    for pair in pairs:
        lengths = [exact(digits) for digits in pair]
        flags = [
            int(lengths[j] % modulus == 0 and lengths[1 - j] % p != 0) for j in (0, 1)
        ]
        for j in (0, 1):
            high[j].append(var(flags[j]))
        residue = lengths[0] // p * invert_scale % p if not any(flags) else 0
        unit = [var(int(r == residue)) for r in range(1, p)]
        units.append(unit)
        row([(x, 1) for x in (high[0][-1], high[1][-1], *unit)], 1)
        for axis, digits in enumerate(pair):
            # Only the negative-valuation length needs a free remainder.
            opposite = high[1 - axis][-1]
            terms = [(z, pow(B, t, modulus)) for t, z in enumerate(digits)]
            total = sum(a * exact([z]) for z, a in terms)
            q = var(total // modulus, (B - 1) * len(digits))
            rem = var(total % modulus if flags[1 - axis] else 0, modulus - 1)
            row([(rem, 1), (opposite, 1 - modulus)], 1 - modulus, 0)
            terms.extend([(q, -modulus), (rem, -1)])
            for r, x in enumerate(unit, 1):
                d = r if axis == 0 else pow(k * r, -1, p)
                terms.append((x, -p * (scale * d % p)))
            row(terms, 0)
    return high, units


def _witness_choice(active, units, table, sides, exact):
    # Used exclusively for the optional validation assignment.
    observed = [
        sum((r + 1) * exact([z]) for r, z in enumerate(group)) for group in units
    ]
    hist = tuple(sorted(r for r in observed if r))
    for axis in (0, 1):
        if not exact([active[axis]]):
            continue
        if sides is not None:
            walls = [
                tuple(sorted(r for r, (on, _) in zip(observed, members) if exact([on])))
                for members in sides[2 * axis : 2 * axis + 2]
            ]
        for j, (all_units, first, second) in enumerate(table[axis]):
            if all_units != hist:
                continue
            if sides is None:
                return (axis, j), (None, None)
            for b in (0, 1):
                if first == walls[b] and (not second or second == walls[1 - b]):
                    return (axis, j), (
                        2 * axis + b,
                        2 * axis + 1 - b if second else None,
                    )
    return None, (None, None)


def _select_table(k, p, high, units, table, sides, var, row, exact):
    """Continuous table weights with binary index bits and an off state."""
    active = [var(int(any(exact([z]) for z in a))) for a in high]
    row([(z, 1) for z in active], 0, 1)
    witness, chosen = _witness_choice(active, units, table, sides, exact)
    counts = [[[] for _ in range(1, p)] for _ in range(3)]
    second = [[], []]
    # Bits may be shared across axes, because at most one axis is active.
    code = [[] for _ in range((len(table[0]) - 1).bit_length())]
    for a in (0, 1):
        row([(z, 1) for z in high[a]] + [(active[a], -p)], 0)
        weights = []
        for j, signature in enumerate(table[a]):
            weight = var(int(witness == (a, j)), 1, False)
            weights.append(weight)
            for bit in range(len(code)):
                if j >> bit & 1:
                    code[bit].append((weight, 1))
            for slot, residues in enumerate(signature):
                for r, n in Counter(residues).items():
                    counts[slot][r - 1].append((weight, -n))
            if signature[2]:
                second[a].append((weight, -1))
        row([(v, 1) for v in weights] + [(active[a], -1)], 0)
    for bit, terms in enumerate(code):
        z = var(0 if witness is None else (witness[1] >> bit) & 1)
        row(terms + [(z, -1)], 0)
    for r, terms in enumerate(counts[0]):
        # Active totals on both sides equal k-p, so these are equalities
        # when a large-prime group actually exists.
        row([(group[r], 1) for group in units] + terms, 0, k)
    if sides is None:
        return

    # Select the actual geometric side(s) for the two forced wall histograms.
    first = None
    for slot in (1, 2):
        choices = [var(int(j == chosen[slot - 1])) for j in range(4)]
        for a in (0, 1):
            flag = [(active[a], -1)] if slot == 1 else second[a]
            row([(choices[2 * a + b], 1) for b in (0, 1)] + flag, 0)
            if slot == 2:
                for b in (0, 1):
                    row([(choices[2 * a + b], 1), (first[2 * a + 1 - b], -1)], -1, 0)
        if slot == 1:
            first = choices
        selected = [[] for _ in range(1, p)]
        for i, group in enumerate(units):
            j = chosen[slot - 1]
            on = 0 if j is None else exact([sides[j][i][0]])
            membership = []
            for r, z in enumerate(group):
                y = var(on * exact([z]), 1, False)
                row([(y, 1), (z, -1)], -1, 0)
                selected[r].append((y, 1))
                membership.append((y, 1))
            # If choice[j] is 1, sum_r y[i,r] equals side[j,i]. At most
            # one residue is available per tile and its capacity is 1.
            for j, choice in enumerate(choices):
                v = sides[j][i][0]
                row(membership + [(v, -1), (choice, 1)], -1, 1)
                row(membership + [(v, -1), (choice, -1)], -1, 1)
        for terms, target in zip(selected, counts[slot]):
            row(terms + target, 0)


def add_cuts(k, F, B, pairs, var, row, exact, sides=None, *, primes=None):
    """Add signed unit multiplicities, and walls when sides are supplied."""
    if F * F % k or len(pairs) != k:
        raise ValueError("invalid grid or tile count")
    if primes is None:
        primes = [
            p
            for p in range(k // 2 + 1, k - 1)
            if all(p % t for t in range(2, isqrt(p) + 1))
        ]
    sizes = {}
    for p in primes:
        if F % p or F % (p * p) == 0:
            raise ValueError("p must divide F exactly once")
        base = signatures(k, p, sides is not None)
        table = [base, tuple(_as_width(s, k, p, 1) for s in base)]
        sizes[p] = len(base)
        high, units = _read_classes(k, p, F, B, pairs, var, row, exact)
        _select_table(k, p, high, units, table, sides, var, row, exact)
    return sizes


if __name__ == "__main__":
    import argparse
    import json

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("k", nargs="?", default=23, type=int)
    parser.add_argument("--jsonl", help="write all signed wall tables")
    args = parser.parse_args()
    k = args.k
    from contextlib import nullcontext

    with open(args.jsonl, "w") if args.jsonl else nullcontext() as stream:
        for p in range(k // 2 + 1, k - 1):
            if any(p % j == 0 for j in range(2, isqrt(p) + 1)):
                continue
            table = signatures(k, p)
            print(
                k,
                p,
                "histograms",
                len({t[0] for t in table}),
                "short walls",
                len({t[1] for t in table}),
                "wall pairs",
                len({t[1:] for t in table}),
                "joint",
                len(table),
                flush=True,
            )
            if stream:
                for all_units, wall1, wall2 in table:
                    print(json.dumps([k, p, all_units, wall1, wall2]), file=stream)
