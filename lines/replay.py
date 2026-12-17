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
    17: (
        1035180,
        31,
        "5d9c39a2ee5edf7aaa3e40cd480c35bb519752dda779e7477a4300561091aee2",
    ),
}
# SHA-256 on sorted raw records (including duplicates and final newlines).
# The order in which an unordered map presents equal sums is immaterial.
BRANCHES = {
    16: [
        (69323, "51314897356c28c22127590d19c6d5586da628db546f0105f12f18d6106b6045"),
        (68747, "a2bdd34b057720d72ca656eb9b3ef23c352e98be131bc3884055711217c8d83c"),
        (71371, "1cb5fd8d22d439061ea4ef06aff6c649b1fb624f4c497829495b31c42df8e6fc"),
    ],
    17: [
        (84503, "63864685d21f2cd0f4cb2b4c93b676dce5a190d0128d831b876b1bb2e1383415"),
        (90874, "11aab80c9c1526ece659e35cc0c3cc0bdf9a4b3bb0db0de44cc0ebad7a2c8485"),
        (88704, "db05f29936c1ce735092bf251ad2d839e6605d0e0fd4bab1697cee1344fc5168"),
    ],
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


def refine_stream(data, refine):
    regular, large = [], []
    for line in data.splitlines(keepends=True):
        (large if int(line.split(None, 3)[2]) >= 128 else regular).append(line)
    if large:
        replacements = run(refine, input=b"".join(large), stdout=subprocess.PIPE).stdout
        return b"".join(regular) + replacements
    return data


def generate(k, temp):
    if k not in BRANCHES:
        binary = build(f"{k}/line{k}.cpp", temp)
        return run(
            binary, "--models", capture_output=False, stdout=subprocess.PIPE
        ).stdout
    census = build(f"{k}/census.cpp", temp)
    solver = build("common/solver.cpp", temp)
    refine = build(f"{k}/refine.cpp", temp) if k >= 17 else None
    result = []
    for shard, expected in enumerate(BRANCHES[k]):
        data = run(
            census, str(shard), str(len(BRANCHES[k])), stdout=subprocess.PIPE
        ).stdout
        check_digest(b"".join(sorted(data.splitlines(keepends=True))), expected)
        # No record is discarded by the 128-bit limit. A failed
        # refinement or incomplete stream stops this run.
        if refine:
            data = refine_stream(data, refine)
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
