"""Generate equations for rare prime factors of primitive board lengths.

Run python generate.py in this directory. Python 3.10+ without packages.
"""

from fractions import Fraction
from itertools import combinations, combinations_with_replacement
from math import lcm


def contains(rows, target, p):
    """Test row-space membership modulo p by elimination."""
    basis = {}
    for step, original in enumerate((*rows, target)):
        row = list(original)
        for i, pivot in basis.items():
            if row[i]:
                row = [(a - row[i] * b) % p for a, b in zip(row, pivot)]
        if step == len(rows):
            return not any(row)
        for i, v in enumerate(row):
            if v:
                scale = pow(v, -1, p)
                basis[i] = [scale * x % p for x in row]
                break


def equations(rows):
    """Return a rational nullspace basis with primitive integer coefficients."""
    n = len(rows[0])
    src = [[Fraction(i) for i in row] for row in rows]
    piv = []
    for j in range(n):
        for k in range(len(piv), len(src)):
            if src[k][j]:
                r = len(piv)
                src[k], src[r] = src[r], src[k]
                src[r] = [v / src[r][j] for v in src[r]]
                for i in range(len(src)):
                    if i != r and src[i][j]:
                        src[i] = [v - src[i][j] * w for v, w in zip(src[i], src[r])]
                piv.append(j)
                break
    eqs = []
    for j in range(n):
        if j in piv:
            continue
        a = [Fraction(0)] * n
        a[j] = Fraction(1)
        for i, ell in enumerate(piv):
            a[ell] = -src[i][j]
        den = lcm(*(v.denominator for v in a))
        eqs.append(tuple(int(v * den) for v in a))
    return tuple(eqs)


def systems(p, r):
    full = (1 << r) - 1
    rows = [(1,) + tuple((m >> i) & 1 for i in range(r)) for m in range(full + 1)]
    for a in combinations_with_replacement(range(1, p), r):
        sums = [0] * (1 << r)
        masks = []
        for m in range(1, full + 1):
            bit = m & -m
            sums[m] = sums[m ^ bit] + a[bit.bit_length() - 1]
            if sums[m] % p == 1:
                masks.append(m)
        if not any(not (i & j) for i, j in combinations(masks, 2)):
            continue
        target = (1,) + tuple(pow(r * v, -1, p) for v in a)
        if not contains([rows[m] for m in masks], target, p):
            continue
        # Future masks cannot mention any ended label. They must cover all
        # unseen labels, and one must be disjoint from the first mask.
        future = {}
        seen = set()
        options = {}

        def visit(
            sequence,
            started,
            ended,
            groups,
            *,
            seen=seen,
            options=options,
            target=target,
            masks=masks,
            future=future,
        ):
            # Each group contains still-active labels that entered together.
            # At most one per group can exit at a given step, or two tiles
            # would have identical horizontal intervals.
            if (
                started == full
                and not (sequence[-1] & sequence[0])
                and all(not (g & (g - 1)) for g in groups)
            ):
                # The row span only depends on the set of masks.
                key = frozenset(sequence)
                if key not in seen:
                    seen.add(key)
                    matrix = [rows[m] for m in sequence]
                    if contains(matrix, target, p):
                        options[equations(matrix)] = sequence
            # Labels entering together need distinct subsequent exits.
            if len(sequence) == r or any(
                g.bit_count() > r + 1 - len(sequence) for g in groups
            ):
                return
            if ended not in future:
                choices = tuple(m for m in masks if not (m & ended))
                possible = 0
                for m in choices:
                    possible |= m
                future[ended] = choices, possible
            choices, possible = future[ended]
            if (possible | started) != full:
                return
            if sequence and all(m & sequence[0] for m in choices):
                return
            for m in choices:
                if sequence and m == sequence[-1]:
                    continue
                if any((g & ~m).bit_count() > 1 for g in groups):
                    continue
                remaining = [g & m for g in groups if g & m]
                if m & ~started:
                    remaining.append(m & ~started)
                visit(sequence + (m,), started | m, ended | (started & ~m), remaining)

        visit((), 0, 0, [])
        if options:
            yield a, options


def listing(values):
    return "{" + ",".join(map(str, values)) + "}"


def write_table(p, r, out, tests):
    count = total = 0
    print(f"template<> struct Table<{p}, {r}> {{", file=out)
    print(f"  struct System {{ int a[{r}]; int coeff[{r}][{r + 1}]; }};", file=out)
    print("  inline static constexpr System rules[] = {", file=out)
    for a, options in systems(p, r):
        count += 1
        for eqs, sequence in sorted(options.items()):
            total += 1
            matrix = [(0,) * (r + 1)] * r
            for eq in eqs:
                j = max(i for i, v in enumerate(eq) if v)
                if j < 1 or eq[j] != 1 or any(matrix[j - 1]):
                    raise ValueError(eq)
                matrix[j - 1] = eq
            print(
                "  {" + listing(a) + "," + listing(map(listing, matrix)) + "},",
                file=out,
            )
            # Synthetic slab lengths proportional to powers of two give
            # distinct widths and exercise each linear system.
            x = [
                p * sum(1 << t for t, m in enumerate(sequence) if m >> i & 1)
                for i in range(r)
            ]
            w = p * ((1 << len(sequence)) - 1)
            if len(set(x)) != r or not all(0 < v < w for v in x):
                raise ValueError(sequence)
            if any(sum(u * v for u, v in zip((w, *x), eq)) for eq in eqs):
                raise ValueError((eqs, sequence))
            print(p, r, w, p + 1, *x, *a, file=tests)
    print("  };\n};", file=out)
    print(f"p={p} r={r} signatures={count} systems={total}", flush=True)


def generate():
    with open("exceptional_data.hpp", "w") as out, open("witness.txt", "w") as tests:
        print("// Generated by generate.py. Rows use (W, w0, ..., w_{r-1}).", file=out)
        print("#pragma once\nnamespace exceptional_detail {", file=out)
        print("template<int P, int R> struct Table;", file=out)
        for p, r in ((11, 6),):
            write_table(p, r, out, tests)
        print("}", file=out)


if __name__ == "__main__":
    generate()
