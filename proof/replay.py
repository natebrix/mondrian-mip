"""Run the graph exclusion and the two 24-tile positive controls.

Default to fresh, temporary plantri output. Pass --graphs to reuse a
directory of k.txt files, or --keep to save freshly generated inputs.
All graph streams must match the committed plantri 5.8 manifest exactly.
"""

import argparse
import hashlib
import json
import subprocess
import tempfile
from pathlib import Path

from network import witness

HERE = Path(__file__).resolve().parent


def generate(plantri, k, path):
    m = k + 1
    with path.open("xb") as stream:
        for n in range((m + 8) // 3, (m + 2) // 2 + 1):
            subprocess.run(
                [str(plantri), "-pa", f"-e{m}", str(n)], stdout=stream, check=True
            )


def verify_input(path, entry):
    digest = hashlib.sha256()
    size = 0
    with path.open("rb") as src:
        while block := src.read(2**20):
            digest.update(block)
            size += block.count(b"\n")
    if digest.hexdigest() != entry["sha256"] or size != entry["graphs"]:
        raise ValueError(
            f"Unexpected graph stream {path} ({size} lines, {digest.hexdigest()})"
        )
    return size


def check_result(stdout, k, n):
    expected = f"SUMMARY {k} 0 {n} 0 {n * (k + 1)} 0\n"
    if stdout != expected:
        raise ValueError(
            f"Unresolved or incomplete k={k} run. Expected {expected!r}, received {stdout[:500]!r}"
        )


def control(scan, temp):
    fixtures = list(witness(HERE.parent / "examples" / "solution.csv"))
    if len(fixtures) != 2:
        raise ValueError("Missing benchmark axis")
    data = temp / "witness.txt"
    data.write_text("".join(line + "\n" for line, _ in fixtures))
    result = subprocess.run(
        [scan, "24", data, "1"], check=False, text=True, stdout=subprocess.PIPE
    )
    outputs = result.stdout.splitlines()
    if result.returncode != 2 or len(outputs) != 3:
        raise RuntimeError(f"Positive control failed: {result.stdout}")
    expected = [
        f"OPEN 24 {j} {1 << edge} {line}" for j, (line, edge) in enumerate(fixtures, 1)
    ]
    if outputs != [*expected, "SUMMARY 24 0 2 0 50 2"]:
        raise RuntimeError(f"Unexpected positive-control masks: {outputs}")
    print(
        "PASS Both exact 24-tile assignments and their marked edges survived.",
        flush=True,
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--scan", type=Path, default=Path("scan"))
    p.add_argument("--plantri", type=Path, default=Path("plantri"))
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--min-k", type=int, default=5)
    p.add_argument("--max-k", type=int, default=23)
    group = p.add_mutually_exclusive_group()
    group.add_argument("--graphs", type=Path, help="Use existing k.txt inputs")
    group.add_argument(
        "--keep",
        type=Path,
        help="Generate here and keep k.txt. Existing files are never overwritten.",
    )
    args = p.parse_args()
    if not 5 <= args.min_k <= args.max_k <= 23 or not 1 <= args.threads <= 128:
        p.error("Require 5 <= min-k <= max-k <= 23 and 1 <= threads <= 128")
    manifest = json.loads((HERE / "inputs.json").read_text())
    graphs = edges = 0
    scan = args.scan.resolve()
    with tempfile.TemporaryDirectory() as tmp:
        temp = Path(tmp)
        control(scan, temp)
        if args.keep:
            args.keep.mkdir(exist_ok=True, parents=True)
        for k in range(args.min_k, args.max_k + 1):
            path = (args.graphs or args.keep or temp) / f"{k}.txt"
            if not args.graphs:
                generate(args.plantri.resolve(), k, path)
            n = verify_input(path, manifest[str(k)])
            result = subprocess.run(
                [scan, str(k), path, str(args.threads)],
                check=False,
                text=True,
                stdout=subprocess.PIPE,
            )
            print(result.stdout, end="", flush=True)
            result.check_returncode()
            check_result(result.stdout, k, n)
            graphs += n
            edges += n * (k + 1)
    print(
        f"PASS k={args.min_k}..{args.max_k} graphs={graphs} marks={edges} unresolved=0"
    )


if __name__ == "__main__":
    main()
