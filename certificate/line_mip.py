"""Optional SciPy/HiGHS cross-check of the clausal 0-1 models.

Run next to line_certificate.py. The check via ten.json is exact and should
be used for certification. This independent floating-point run is diagnostic.
"""

import argparse

import numpy as np
from line_certificate import boards, clauses
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csr_matrix


def model(formula):
    cols, vals, left, ptr = [], [], [], [0]
    for clause in formula:
        rhs = 1
        for lit in clause:
            cols.append(abs(lit) - 1)
            if lit > 0:
                vals.append(1)
            else:
                vals.append(-1)
                rhs -= 1
        left.append(rhs)
        ptr.append(len(cols))
    matrix = csr_matrix((vals, cols, ptr), dtype=float)
    return {
        "c": np.zeros(matrix.shape[1]),
        "integrality": 1,
        "bounds": Bounds(0, 1),
        "constraints": LinearConstraint(matrix, left, np.inf),
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--through", type=int, default=10)
    kmax = p.parse_args().through
    if kmax < 2:
        p.error("Counts start at two")
    for k in range(2, kmax + 1):
        solved = 0
        for case in boards(k):
            params = model(clauses(*case))
            answer = milp(**params)
            if answer.status != 2:
                raise RuntimeError(f"{k=}, {case[:2]}: {answer.message}")
            solved += 1
        print(f"k={k}  MILPs reported infeasible={solved}", flush=True)


if __name__ == "__main__":
    main()
