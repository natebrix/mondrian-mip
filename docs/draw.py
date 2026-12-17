"""Render the successful example at the x-coordinate with three outgoing tiles."""

import json
from pathlib import Path

root = Path(__file__).resolve().parents[1]
data = json.loads((root / "examples/run.json").read_text())["result"]
W, H = data["width"], data["height"]
tiles = data["tiles"]
seam = next(a for a, _, _, _ in tiles if sum(x == a for x, _, _, _ in tiles) == 3)
s = 720 / W
body = [
    f'<svg xmlns="http://www.w3.org/2000/svg" width="720" height="{round(H * s)}" viewBox="0 0 720 {H * s:.4f}" role="img">',
    "<title>24 equal-area tiles on a 16,128 by 13,200 rectangle</title>",
    "<desc>Tile 8 on the left meets 9, 11 and 13 on the right at x equals 6888. Their heights balance exactly.</desc>",
]
for i, (x, y, w, h) in enumerate(tiles, 1):
    fill = "#a6dcd5" if x + w == seam else "#efb67f" if x == seam else "#f6f5ed"
    body.append(
        f'<rect x="{x * s:.4f}" y="{y * s:.4f}" width="{w * s:.4f}" height="{h * s:.4f}" fill="{fill}" stroke="#182f39" stroke-width="1.5"/>'
    )
    body.append(
        f'<text x="{(x + w / 2) * s:.4f}" y="{(y + h / 2) * s:.4f}" text-anchor="middle" dominant-baseline="central" font-family="sans-serif" font-weight="500" font-size="15" fill="#142e3a">{i}</text>'
    )
body.append(
    f'<rect x="1" y="1" width="718" height="{H * s - 2:.4f}" stroke="#142e3a" stroke-width="2" fill="none"/>'
)
body.append("</svg>")
(root / "examples/partition.svg").write_text("\n".join(body) + "\n")
