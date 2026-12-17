"""Verify the 13-piece residual models using an integer bitset RUP checker.

Usage: ./line_bound --thirteen --models | python3 -S residual13.py thirteen.json.gz
Use --make (without Python's -S option) to generate a proof with python-sat.
"""

import argparse
import gzip
import json
import sys
from pathlib import Path

from line_certificate import prove
from residual_certificate import model_clauses


def check(formula, proof):
    """Represent ±x as adjacent bits. Binary clauses become two implications."""
    n = max(abs(lit) for c in formula for lit in c)
    even = ((1 << (2 * n)) - 1) // 3
    implications = [0] * (2 * n)
    long = []
    units = 0

    def opposite(bits):
        return ((bits & even) << 1) | ((bits >> 1) & even)

    def index(lit):
        return 2 * (abs(lit) - 1) + (lit < 0)

    def mask(clause):
        out = 0
        for lit in clause:
            out |= 1 << index(lit)
        return out

    def add(clause):
        nonlocal units
        if len(clause) == 2:
            i, j = map(index, clause)
            implications[i ^ 1] |= 1 << j
            implications[j ^ 1] |= 1 << i
        elif len(clause) > 2:
            long.append(mask(clause))
        elif clause:
            units |= mask(clause)
        else:
            units |= 3  # Contradictory units.

    def conflict(clause):
        new = units | opposite(mask(clause))
        assigned = 0
        while new:
            while new:
                assigned |= new
                if assigned & opposite(assigned):
                    return True
                consequences = 0
                while new:
                    bit = new & -new
                    consequences |= implications[bit.bit_length() - 1]
                    new ^= bit
                new = consequences & ~assigned
            allowed = ~opposite(assigned)
            for previous in long:
                if previous & assigned:
                    continue
                left = previous & allowed
                if not left:
                    return True
                if not (left & (left - 1)):
                    new |= left
        return False

    for clause in formula:
        add(clause)
    if not isinstance(proof, list) or not proof or proof[-1] != []:
        raise ValueError("Missing final contradiction")
    for clause in proof:
        if not isinstance(clause, list) or not all(
            type(lit) is int and 1 <= abs(lit) <= n for lit in clause
        ):
            raise ValueError("Invalid proof format")
        if not conflict(clause):
            raise ValueError(f"Invalid RUP clause {clause}")
        add(clause)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("proof", type=Path)
    parser.add_argument("--make", action="store_true")
    args = parser.parse_args()
    models = [json.loads(s) for s in sys.stdin if s.strip()]
    if (
        len(models) != 146
        or len({(m["W"], m["H"]) for m in models if m["k"] == 13}) != 146
    ):
        raise ValueError("Expected 146 distinct residual 13-piece boards")
    compressed = args.proof.suffix == ".gz"
    data = []
    if not args.make:
        raw = args.proof.read_bytes()
        data = json.loads(gzip.decompress(raw) if compressed else raw)
    count = steps = 0
    for i, m in enumerate(models):
        W, H = m["W"], m["H"]
        formula = list(model_clauses(m))
        if args.make:
            data.append([W, H, prove(formula)])
        if i >= len(data) or len(data[i]) != 3 or data[i][:2] != [W, H]:
            raise ValueError(f"Wrong board {W} x {H}")
        check(formula, data[i][2])
        steps += len(data[i][2])
        count += len(formula)
        print(
            f"{W} x {H}: {len(formula)} clauses, {len(data[i][2])} RUP steps",
            flush=True,
        )
    if len(models) != len(data):
        raise ValueError("Unexpected extra proofs")
    if args.make:
        raw = (json.dumps(data, separators=(",", ":")) + chr(10)).encode()
        args.proof.write_bytes(gzip.compress(raw, mtime=0) if compressed else raw)
    print(
        f"Verified {len(models)} residual models, {count} inequalities and {steps} RUP steps"
    )


if __name__ == "__main__":
    main()
