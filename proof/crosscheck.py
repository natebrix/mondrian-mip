"""Compare modular.hpp in portable and AVX512BW modes on generated graphs.

Run with a directory of plantri ASCII files 5.txt through 23.txt. Optional
--witness accepts the two 24-tile positive test graphs in plantri ASCII.
Temporary executables live in an automatically removed temporary directory.
"""

import argparse
import random
import subprocess
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent


def compile_probe(out, vector):
    flags = ["-march=native"] if vector else ["-mno-avx512bw"]
    subprocess.run(
        ["g++", "-std=c++17", "-O3", *flags, str(HERE / "probe.cpp"), "-o", str(out)],
        check=True,
    )


def run(executable, k, limit, data):
    output = subprocess.run(
        [str(executable), str(k), str(limit)],
        input=data,
        stdout=subprocess.PIPE,
        check=True,
    ).stdout
    rows = [tuple(map(int, line.split())) for line in output.splitlines()]
    if len(rows) != len(data.splitlines()):
        raise ValueError(f"Wrong result count at k={k}")
    return rows


def check(path, vector, k, limit, data, expected=True):
    rows = run(path, k, limit, data)
    if vector and rows != run(vector, k, limit, data):
        raise ValueError(f"Portable and SIMD disagree at k={k}")
    if expected and any(row[0] for row in rows):
        raise ValueError(f"Unresolved input at k={k}")
    print(
        f"k={k:2d} p<={limit} graphs={len(rows)} "
        f"open={sum(row[0].bit_count() for row in rows)} "
        f"roots={sum(row[1] for row in rows)} singular={sum(row[2] for row in rows)}",
        flush=True,
    )
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("graphs", type=Path)
    parser.add_argument("--witness", type=Path)
    parser.add_argument("--small", action="store_true", help="Only k through 11")
    opts = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        scalar = Path(tmp) / "scalar"
        native = Path(tmp) / "native"
        defs = subprocess.check_output(
            ["g++", "-march=native", "-dM", "-E", "-x", "c++", "-"], input=b""
        )
        has_vector = b"__AVX512BW__" in defs
        if b"__x86_64__" in defs:
            compile_probe(scalar, False)
        else:
            compile_probe(scalar, True)
        if has_vector:
            compile_probe(native, True)
        else:
            print("AVX512BW unavailable. Checking portable results only.")
            native = None
        for k in range(5, 12 if opts.small else 19):
            check(scalar, native, k, 67, (opts.graphs / f"{k}.txt").read_bytes())
        if opts.small:
            return
        # Repeat the original deterministic sample of the 272,530,835-byte
        # plantri 5.8 file when the assembly order and line endings match.
        file = opts.graphs / "23.txt"
        upper = min(271_000_000, file.stat().st_size - 2048)
        if upper <= 0:
            raise ValueError("Expected the full 23-tile graph file")
        rng = random.Random(112)
        with file.open("rb") as graph:
            sample = []
            for _ in range(3000):
                graph.seek(rng.randrange(upper))
                graph.readline()
                sample.append(graph.readline())
        check(scalar, native, 23, 29, b"".join(sample), expected=False)
        with file.open("rb") as graph:
            for _ in range(1_999_999):
                graph.readline()
            window = b"".join(graph.readline() for _ in range(2000))
        if len(window.splitlines()) != 2000:
            raise ValueError("Incomplete graph file")
        check(scalar, native, 23, 67, window)
        if opts.witness:
            rows = check(
                scalar, native, 24, 67, opts.witness.read_bytes(), expected=False
            )
            if not rows or any(row[0] == 0 for row in rows):
                raise ValueError("A genuine 24-tile graph was rejected")
        print("All checks passed")


if __name__ == "__main__":
    main()
