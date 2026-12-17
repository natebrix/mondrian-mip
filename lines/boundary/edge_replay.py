"""Independent integer replay of 14-, 15-, 16- and 17-tile model exports, plus an optional HiGHS MILP."""

import argparse
import json
import subprocess
import sys
from pathlib import Path


def encode(m):
    k, W, H = m["k"], m["W"], m["H"]
    D = m["widths"]
    if not all(type(x) is int and x > 0 for x in (k, W, H, *D)):
        raise ValueError("Invalid dimensions")
    area, rem = divmod(W * H, k)
    if (
        not k <= len(D) <= 63
        or W * H >= 2**63
        or rem
        or len(set(D)) != len(D)
        or any(area % w for w in D)
    ):
        raise ValueError("Invalid board or widths")
    yield (k, W, H, len(D), *D)
    for key, target, lengths in (("rows", W, D), ("cols", H, [area // w for w in D])):
        yield (len(m[key]),)
        for row in m[key]:
            if len(set(row)) != len(row) or any(
                type(j) is not int or not 0 <= j < len(D) for j in row
            ):
                raise ValueError("Invalid line")
            if sum(lengths[j] for j in row) != target:
                raise ValueError("Invalid line sum")
            yield (len(row), *row)
    yield (len(m["profiles"]),)
    for p, qs in m["profiles"].items():
        p = int(p)
        if not 2 <= p <= k:
            raise ValueError("Invalid prime")
        size = valuation(area, p) + 1
        yield p, len(qs), size
        for q in qs:
            if (
                len(q) != size
                or sum(q) != k
                or any(type(v) is not int or v < 0 for v in q)
            ):
                raise ValueError("Invalid exponent counts")
            yield q


def valuation(x, p):
    e = 0
    while x % p == 0:
        e += 1
        x //= p
    return e


def run(m, engine):
    data = "".join(" ".join(map(str, line)) + "\n" for line in encode(m))
    out = subprocess.run(
        [str(engine.resolve())], text=True, input=data, check=True, capture_output=True
    )
    lines = iter(out.stdout.splitlines())
    axes = []
    for expected in [0, 1]:
        W, H, d, edges, pairs, survivors, n = map(int, next(lines).split())
        if (W, H, d) != (m["W"], m["H"], expected):
            raise ValueError("Bad solver response")
        options = []
        for _ in range(n):
            must, pool, pivot, t, *cs = map(int, next(lines).split())
            if t != len(cs):
                raise ValueError("Wrong column count")
            options.append((must, pool, pivot, cs))
        axes.append((d, edges, pairs, survivors, options))
    label, joint = next(lines).split()
    if label != "joint" or joint not in ("0", "1"):
        raise ValueError("Bad compatibility output")
    if next(lines, None) is not None:
        raise ValueError("Unexpected output")
    return axes, joint == "1"


def can_cover(option, k):
    """Every required label must be covered, and k labels must be available."""
    must, pool, _, columns = option
    covered = 0
    for pattern in columns:
        covered |= pattern
    return not (must & ~covered) and (pool & covered).bit_count() >= k


def mip(m, axis, witness=None):
    from scipy.optimize import Bounds, LinearConstraint, milp
    from scipy.sparse import coo_matrix

    d, _, _, _, options = axis
    k, W, H = m["k"], m["W"], m["H"]
    D = m["widths"]
    length = W if d == 0 else H
    sizes = D if d == 0 else [W * H // k // w for w in D]
    ubs = []
    integer = []
    row = []
    col = []
    data = []
    lo = []
    hi = []

    def variables(n, upper=1, binary=True):
        start = len(ubs)
        ubs.extend([upper] * n)
        integer.extend([int(binary)] * n)
        return range(start, start + n)

    def add(terms, lower, upper):
        for j, x in terms:
            if x:
                row.append(len(lo))
                col.append(j)
                data.append(x)
        lo.append(lower)
        hi.append(upper)

    used = variables(len(D))
    add([(i, 1) for i in used], k, k)
    choose = variables(len(options))
    # A chosen option must supply every required label and at least k in
    # total. Fixing these impossible binaries accelerates large 17-piece cases.
    if k == 17:
        for i, option in zip(choose, options):
            if not can_cover(option, k):
                ubs[i] = 0
    profile_selection = []
    add([(i, 1) for i in choose], 1, 1)
    for p, qs in m["profiles"].items():
        q = variables(len(qs))
        profile_selection.append(q[0])
        add([(i, 1) for i in q], 1, 1)
        for e in range(len(qs[0])):
            group = [(i, 1) for i, w in zip(used, D) if valuation(w, int(p)) == e]
            add(group + [(i, -v[e]) for i, v in zip(q, qs)], 0, 0)
    sums = [[(i, -w)] for i, w in zip(used, sizes)]
    witness_terms = {}
    for var, (_, _, _, patterns) in zip(choose, options):
        weights = variables(len(patterns), length, False)
        if (
            witness is not None
            and not witness_terms
            and set(patterns) == witness.keys()
        ):
            witness_terms = {
                var: 1,
                **{j: witness[mask] for j, mask in zip(weights, patterns)},
            }
        add([(var, -length)] + [(i, 1) for i in weights], 0, 0)
        for j, mask in zip(weights, patterns):
            while mask:
                b = mask & -mask
                sums[b.bit_length() - 1].append((j, 1))
                mask ^= b
    for i, line in enumerate(sums):
        bit = 1 << i
        add(line, 0, 0)
        add(
            [(used[i], 1)]
            + [(s, -1) for s, (must, _, _, _) in zip(choose, options) if must & bit],
            0,
            1,
        )
        add(
            [(used[i], -1)]
            + [(s, 1) for s, (_, pool, _, _) in zip(choose, options) if pool & bit],
            0,
            1,
        )
    if witness is not None:
        # On the regression instance all labels and the unique profile
        # of each prime must be active. Verify a concrete assignment to
        # every variable against the integer coefficients before HiGHS.
        if not witness_terms:
            raise ValueError("No model option covers the known lines")
        vals = [witness_terms.get(i, 0) for i in range(len(ubs))]
        for i in [*used, *profile_selection]:
            vals[i] = 1
        lhs = [0] * len(lo)
        for r, c, v in zip(row, col, data):
            lhs[r] += v * vals[c]
        if any(v < 0 or v > u for v, u in zip(vals, ubs)) or any(
            not l <= v <= h for l, v, h in zip(lo, lhs, hi)
        ):
            raise ValueError("The known assignment violates a model constraint")
    A = coo_matrix((data, (row, col)), shape=(len(lo), len(ubs))).tocsc()
    res = milp(
        [0.0] * len(ubs),
        integrality=integer,
        bounds=Bounds(0, ubs),
        constraints=LinearConstraint(A, lo, hi),
        # HiGHS 1.8.0 presolve rejected the checked 24-piece assignment.
        options={"presolve": False},
    )
    return res.status, A.shape


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--engine", type=Path, default=Path("./edge_support"))
    parser.add_argument("--k", type=int, choices=(14, 15, 16, 17), default=15)
    parser.add_argument("--mip", action="store_true")
    parser.add_argument("--expect", type=int, help="Required number of exported models")
    args = parser.parse_args()
    expected = args.expect
    if expected is None:
        expected = {14: 21, 15: 55, 16: 6, 17: 31}[args.k]
    seen = set()
    num = solved = 0
    for line in sys.stdin:
        m = json.loads(line)
        key = m["W"], m["H"]
        if args.k == 17:
            key = (*key, tuple(m["widths"]))
        if m["k"] != args.k or key in seen:
            raise ValueError("Unexpected board")
        seen.add(key)
        axes, joint = run(m, args.engine)
        if joint:
            raise RuntimeError(f"Unresolved board {key}")
        txt = f"{key[0]} x {key[1]}, opposite pairs {axes[0][2]} + {axes[1][2]}, survivors {axes[0][3]} + {axes[1][3]}, joint 0"
        if args.k == 17:
            txt += f", labels {len(key[2])}, record {len(seen)}"
        if args.mip:
            case = min(axes, key=lambda a: len(a[4]) or float("inf"))
            if case[4]:
                status, shape = mip(m, case)
                txt += f", axis {case[0]}, {len(case[4])} options, {shape[1]} variables, {shape[0]} rows"
                if status == 2:
                    solved += 1
                    txt += ", infeasible"
                elif status == 0 and any(not a[4] for a in axes):
                    txt += ", feasible on this axis, opposite axis has no option"
                else:
                    raise RuntimeError(
                        f"Unresolved MILP on {key}, SciPy status {status}"
                    )
            else:
                txt += ", no options after preprocessing"

        num += sum(a[2] for a in axes)
        print(txt, flush=True)
    if not seen or (expected is not None and len(seen) != expected):
        raise ValueError("Incomplete model stream")
    cases = "models" if args.k == 17 else "boards"
    print(
        f"Exact check excluded {len(seen)} {cases} after testing {num} opposite pairs"
    )
    if args.mip:
        print(
            f"HiGHS excluded {solved} {cases}, {len(seen) - solved} excluded by the empty opposite axis"
        )
