"""Check census records and hash their complete, bytewise-sorted multiset.

Run python3 audit_stream.py cases.0 cases.1 cases.2
"""

import sys
from hashlib import sha256
from pathlib import Path


def audit(path):
    rows = path.read_bytes().splitlines(keepends=True)
    digest = sha256()
    boards = set()
    large = maximum = 0
    for line in sorted(rows):
        digest.update(line)
        w, h, n, f, *widths = map(int, line.split())
        a, rem = divmod(w * h, 18)
        if not (
            line.endswith(b"\n")
            and w >= h > 0
            and rem == 0
            and 0 <= f <= 18 <= n <= 1156
            and len(widths) == len(set(widths)) == n
            and all(0 < j < w and a % j == 0 and 0 < a // j < h for j in widths)
        ):
            raise ValueError(f"Invalid record in {path} for {w} by {h}")
        boards.add((w, h))
        large += n >= 128
        maximum = max(maximum, n)
    print(path, len(rows), len(boards), maximum, large, digest.hexdigest())
    return boards


if __name__ == "__main__":
    if not sys.argv[1:]:
        raise SystemExit("Supply at least one stream path.")
    print("file records distinct_boards max_labels large_records sha256_sorted")
    seen = set()
    for filename in sys.argv[1:]:
        boards = audit(Path(filename))
        if boards & seen:
            raise ValueError("A board occurred on multiple shards.")
        seen.update(boards)
