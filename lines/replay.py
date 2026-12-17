"""Build and replay the line exclusions after k=13, checking every export."""

import argparse
import hashlib
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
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
    18: (1066008, 0, None),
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
    18: [
        (130059, "52b12331e560ebf85e10020a43f8ff8a3d93f88cd6084004eadd17a3ba21b90f"),
        (137473, "1b3ea6c62cafaa156f494109c99ab7c1b4fc42d767880614c472b3008183b2a8"),
        (125158, "e88322af6d3e5104791d1e3d1bf62cc6d75b8e712f85b0d933e56fa25a1bdafa"),
    ],
}
# Additional checks at 18. The flow model closes without residual
# exports, so verify the refined input and the size of each search.
REFINED_18 = [
    (130255, "d6d178eae3ec1abe229ea28c3c91586b529cc555c3be744b9af6808154a1e8da"),
    (137472, "105431d1ed9e0310ded59c6f1a9bf24f44ffd406eb1780346dbc4a360594df84"),
    (127363, "e1ffddfac96d3b0336c8b4eca3b72928140857f815be729bc2f6aa2ff011610c"),
]
SWEEP_18 = [(60676, 117957982), (65852, 128109067), (61528, 134852762)]


def run(*cmd, **kwargs):
    try:
        return subprocess.run(cmd, check=True, **kwargs)
    except subprocess.CalledProcessError as exc:
        if exc.stderr:
            print(exc.stderr.decode(errors="replace"), file=sys.stderr)
        raise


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


def generate(k, temp, jobs):
    if k not in BRANCHES:
        binary = build(f"{k}/line{k}.cpp", temp)
        return run(binary, "--models", stdout=subprocess.PIPE).stdout
    census = build(f"{k}/census.cpp", temp)
    solver = build("common/solver.cpp", temp)
    refine = build(f"{k}/refine.cpp", temp) if k >= 17 else None

    def shard_run(shard):
        expected = BRANCHES[k][shard]
        data = run(
            census, str(shard), str(len(BRANCHES[k])), stdout=subprocess.PIPE
        ).stdout
        check_digest(b"".join(sorted(data.splitlines(keepends=True))), expected)
        # No record is discarded by the 128-bit limit. A failed
        # refinement or incomplete stream stops this run.
        if refine:
            data = refine_stream(data, refine)
        if k == 18:
            check_digest(
                b"".join(sorted(data.splitlines(keepends=True))), REFINED_18[shard]
            )
        result = run(solver, str(k), "--models", input=data, capture_output=True)
        summary = result.stderr.decode().strip().splitlines()
        if not summary or summary[-1].split()[:4] != [
            "k",
            str(k),
            "branches",
            str(data.count(b"\n")),
        ]:
            raise RuntimeError(f"Solver count mismatch at {k}, shard {shard}")
        if k == 18:
            visits, nodes = SWEEP_18[shard]
            if (
                summary[0] != f"sweeps {visits} row paths 0 states {nodes}"
                or result.stdout
            ):
                raise RuntimeError(
                    f"Unexpected sweep outcome on shard {shard}: {summary}"
                )
        print(f"Shard {shard}", *summary, sep="\n", flush=True)
        return result.stdout

    with ThreadPoolExecutor(max_workers=jobs) as workers:
        # map yields results in shard order, regardless of completion order.
        return b"".join(workers.map(shard_run, range(len(BRANCHES[k]))))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--k", type=int, choices=sorted(EXPECTED))
    parser.add_argument(
        "--mip", action="store_true", help="also run compact HiGHS checks"
    )
    parser.add_argument("--export", type=Path, help="save verified JSONL files here")
    parser.add_argument(
        "--jobs",
        type=int,
        choices=(1, 2, 3),
        default=1,
        help="maximum number of concurrent census/solver shards at 16 and above",
    )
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
            models = generate(k, temp, args.jobs)
            if k == 18:
                print("All 18-piece records excluded before the boundary MILP")
                continue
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
        if args.k in (None, 18):
            probe = build("18/sweep_probe.cpp", temp)
            run(
                sys.executable,
                ROOT / "18/sweep_oracle.py",
                "--probe",
                probe,
                *mip,
                input=(ROOT.parent / "examples/solution.csv").read_bytes(),
            )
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
