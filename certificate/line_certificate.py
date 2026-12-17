"""Reproducible RUP proofs for a Boolean integer-program relaxation.

Checking an existing proof uses only Python 3.10+ standard library. Producing
one uses Glucose through the optional python-sat package. See README.md.
"""

import argparse
import json
from itertools import combinations
from math import factorial, gcd, lcm
from pathlib import Path


def factors(n):
    out = {}
    p = 2
    while p * p <= n:
        while n % p == 0:
            n //= p
            out[p] = out.get(p, 0) + 1
        p += 1
    if n > 1:
        out[n] = 1
    return out


def divisors(n):
    d = [1]
    for p, a in factors(n).items():
        d = [t * p**i for t in d for i in range(a + 1)]
    return sorted(d)


def covered(target, lengths):
    bits = 1
    mask = (1 << (target + 1)) - 1
    for d in lengths:
        if d <= target:
            bits |= (bits << d) & mask
        if bits >> target:
            return True
    return False


def boards(k):
    F = k * factorial(k - 2)
    for A in divisors(factorial(k - 1)):
        ds = divisors(A)
        if len(ds) < k:
            continue
        for W in divisors(k * A):
            H = k * A // W
            if W > H:
                break
            if F % W or F % H:
                continue
            D = [d for d in ds if d < W and A // d < H]
            while len(D) >= k and gcd(*D) == 1 and lcm(*D) == A:
                supported = [
                    d
                    for d in D
                    if covered(W - d, (v for v in D if v != d))
                    and covered(H - A // d, (A // v for v in D if v != d))
                ]
                if D == supported:
                    yield W, H, A, D
                    break
                D = supported


def lines(total, weights):
    """All exact transversal patterns with one bit per tile shape."""
    reach = [1]
    for a in weights:
        reach.append(reach[-1] | (reach[-1] << a))

    def visit(i, left, mask):
        if left == 0:
            yield mask
            return
        if not ((reach[i] >> left) & 1):
            return
        d = weights[i - 1]
        if d <= left:
            yield from visit(i - 1, left - d, mask | (1 << (i - 1)))
        yield from visit(i - 1, left, mask)

    return list(visit(len(weights), total, 0))


def clauses(W, H, A, D):
    row = lines(W, D)
    col = lines(H, [A // v for v in D])
    tiles = range(1, len(D) + 1)
    R = range(tiles.stop, tiles.stop + len(row))
    C = range(R.stop, R.stop + len(col))
    yield list(tiles)
    for i in tiles:
        m = 1 << (i - 1)
        for ids, pats in ((R, row), (C, col)):
            hit = [j for j, t in zip(ids, pats) if t & m]
            yield [-i, *hit]
            for j in hit:
                yield [i, -j]
    for i, r in zip(R, row):
        for j, c in zip(C, col):
            if (r & c).bit_count() != 1:
                yield [-i, -j]
    for p in factors(A):
        yield [i for i, d in zip(tiles, D) if d % p]
        yield [i for i, d in zip(tiles, D) if (A // d) % p]
    for i, j in combinations(tiles, 2):
        u, v = 1 << (i - 1), 1 << (j - 1)
        # Width i is smaller, height i is larger.
        yield [-i, -j] + [s for s, m in zip(R, row) if m & (u | v) == u]
        yield [-i, -j] + [s for s, m in zip(C, col) if m & (u | v) == v]


def prove(formula):
    from pysat.solvers import Solver

    with Solver(name="glucose4", with_proof=True) as s:
        s.append_formula(formula)
        if s.solve() is not False:
            raise RuntimeError("The relaxation did not exclude this board")
        proof = []
        for line in s.get_proof():
            if line.startswith("d"):
                continue
            terms = list(map(int, line.split()))
            proof.append(terms[:-1])
            if not proof[-1]:
                return proof
        return proof + [[]]


def check(formula, proof):
    """Each clause is checked by refuting its negation by unit propagation."""
    from collections import defaultdict

    occurs = defaultdict(list)
    units = []

    def add(clause):
        if len(clause) <= 1:
            units.extend(clause)
            if not clause:
                units.extend([1, -1])
        else:
            for lit in clause:
                occurs[lit].append(clause)

    for clause in formula:
        add(clause)

    def conflict(clause):
        queue = units + [-lit for lit in clause]
        assigned = set()
        for lit in queue:
            if lit in assigned:
                continue
            if -lit in assigned:
                return True
            assigned.add(lit)
            for previous in occurs[-lit]:
                unassigned = 0
                for v in previous:
                    if v in assigned:
                        break
                    if -v not in assigned:
                        if unassigned:
                            break
                        unassigned = v
                else:
                    if not unassigned:
                        return True
                    queue.append(unassigned)
        return False

    if not isinstance(proof, list) or not proof or proof[-1] != []:
        raise ValueError("Missing final contradiction")
    for clause in proof:
        if not isinstance(clause, list) or not all(
            type(v) is int and v != 0 for v in clause
        ):
            raise ValueError("Invalid proof format")
        if not conflict(clause):
            raise ValueError(f"Invalid RUP clause {clause}")
        add(clause)


def run(limit, path, make):
    data = [] if make else json.loads(path.read_text())
    i = 0
    for k in range(2, limit + 1):
        n = steps = count = 0
        for W, H, A, D in boards(k):
            formula = list(clauses(W, H, A, D))
            if make:
                data.append([k, W, H, prove(formula)])
            if i >= len(data) or len(data[i]) != 4 or data[i][:3] != [k, W, H]:
                raise ValueError(f"Missing board {(k, W, H)}")
            proof = data[i][3]
            check(formula, proof)
            steps += len(proof)
            count += len(formula)
            i += 1
            n += 1
        print(f"k={k}  boards={n}  inequalities={count}  RUP steps={steps}", flush=True)
    if i != len(data):
        raise ValueError("Extra proofs in file")
    if make:
        path.write_text(
            "["
            + ",\n".join(json.dumps(item, separators=(",", ":")) for item in data)
            + "]\n"
        )
    print(f"Verified minimum count greater than {limit} under the stated reductions")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path)
    parser.add_argument("--make", action="store_true")
    parser.add_argument("--through", default=10, type=int)
    args = parser.parse_args()
    if args.through < 2:
        parser.error("Counts start at two")
    run(args.through, args.file, args.make)
