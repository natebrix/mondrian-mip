"""Build and replay the line exclusions after k=13, checking every export."""

import argparse
import hashlib
import subprocess
import sys
import tempfile
from pathlib import Path

from board_audit import count_boards

ROOT = Path(__file__).resolve().parent
# Board counts before any shape filters, then residual count and SHA-256.
EXPECTED = {
    14: (43614, 21, "2f5fd283916f5ecd0a16f75d1a5f870e10f6be75acb94486b2107ff0697f8919"),
    15: (
        210608,
        55,
        "515b2dce8c076d8d0cd0f4b681246ad9f1c2a1f6b92e3e85dd3814bb7339116b",
    ),
    16: (523830, 6, "ee359e9a569ac0cd8689bceee8acb81c8815ac71cd37d2543d350548bf7e5ef6"),
}
# SHA-256 on sorted raw records (including duplicates and final newlines).
# The order in which an unordered map presents equal sums is immaterial.
BRANCHES = {
    16: [
        (69323, "51314897356c28c22127590d19c6d5586da628db546f0105f12f18d6106b6045"),
        (68747, "a2bdd34b057720d72ca656eb9b3ef23c352e98be131bc3884055711217c8d83c"),
        (71371, "1cb5fd8d22d439061ea4ef06aff6c649b1fb624f4c497829495b31c42df8e6fc"),
    ]
}


def run(*cmd, **kwargs):
    return subprocess.run(cmd, check=True, **kwargs)


def build(source, temp):
    binary = temp / Path(source).stem
    run("g++", "-O3", "-march=native", "-std=c++17", ROOT / source, "-o", binary)
    return binary


def check_digest(data, expected):
    actual = len(data.splitlines()), hashlib.sha256(data).hexdigest()
    if actual != expected:
        raise RuntimeError(f"Export {actual} differs from reference {expected}")
    print(f"Verified {actual[0]} records, SHA-256 {actual[1]}", flush=True)


def generate(k, temp):
    if k not in BRANCHES:
        binary = build(f"{k}/line{k}.cpp", temp)
        return run(
            binary, "--models", capture_output=False, stdout=subprocess.PIPE
        ).stdout
    census = build(f"{k}/census.cpp", temp)
    solver = build("common/solver.cpp", temp)
    result = []
    for shard, expected in enumerate(BRANCHES[k]):
        data = run(
            census, str(shard), str(len(BRANCHES[k])), stdout=subprocess.PIPE
        ).stdout
        check_digest(b"".join(sorted(data.splitlines(keepends=True))), expected)
        # The run is only accepted when both subprocesses have succeeded.
        result.append(
            run(solver, str(k), "--models", input=data, stdout=subprocess.PIPE).stdout
        )
    return b"".join(result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--k", type=int, choices=sorted(EXPECTED))
    parser.add_argument(
        "--mip", action="store_true", help="also run compact HiGHS checks"
    )
    parser.add_argument("--export", type=Path, help="save verified JSONL files here")
    args = parser.parse_args()
    mip = ["--mip"] if args.mip else []
    with tempfile.TemporaryDirectory() as td:
        temp = Path(td)
        engine = build("boundary/edge_support.cpp", temp)
        for k in [args.k] if args.k else EXPECTED:
            count, remaining, digest = EXPECTED[k]
            if count_boards(k) != count:
                raise RuntimeError(f"Unexpected board count at {k}")
            print(f"Testing {k} pieces on {count} primitive boards", flush=True)
            models = generate(k, temp)
            check_digest(models, (remaining, digest))
            run(
                sys.executable,
                "-I",
                ROOT / "boundary/edge_replay.py",
                "--engine",
                engine,
                "--k",
                str(k),
                *mip,
                input=models,
            )
            if args.export:
                args.export.mkdir(exist_ok=True, parents=True)
                (args.export / f"models{k}.jsonl").write_bytes(models)
        # The known example is used only here, after the exclusions.
        run(
            sys.executable,
            ROOT / "boundary/edge_positive.py",
            "--engine",
            engine,
            *mip,
            input=(ROOT.parent / "examples/solution.csv").read_bytes(),
        )


if __name__ == "__main__":
    main()
