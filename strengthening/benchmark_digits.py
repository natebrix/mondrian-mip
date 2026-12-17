"""Compare the two free HiGHS models and the exact presolver with one thread."""

import argparse
import sys
import warnings
from pathlib import Path
from time import perf_counter

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import strong
from scipy.optimize import milp
from support import supports

import complete


def benchmark(seconds=1.5):
    for k in range(5, 11):
        for module in (complete, strong):
            model, _, _ = module.build(k)
            start = perf_counter()
            with warnings.catch_warnings():
                # SciPy forwards the HiGHS thread limit via its raw options.
                warnings.filterwarnings("ignore", "Unrecognized options.*threads")
                result = milp(**model, options={"threads": 1, "time_limit": seconds})
            print(
                k,
                module.__name__,
                result.status,
                round(perf_counter() - start, 3),
                result.message,
                flush=True,
            )
        start = perf_counter()
        stats = supports(k)
        print(
            k,
            "presolve",
            stats["possible"],
            round(perf_counter() - start, 3),
            flush=True,
        )
    for module in (complete, strong):
        for k in [23, 24]:
            model, _, _ = module.build(k)
            A = model["constraints"].A
            print(k, module.__name__, A.shape, A.nnz, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seconds", type=float, default=1.5)
    benchmark(parser.parse_args().seconds)
