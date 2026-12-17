# Strengthening the factorial-grid MILP

The minimum-count search allows every rational rectangular canvas. Independent horizontal and vertical scaling preserves equal areas and distinct widths. Conversely, multiplying horizontal coordinates of a width-distinct integer tiling of the F-square by F+1 makes every tile wider than every tile is tall. The canvas and pieces are then nonsquare and rotated matches are impossible.

## Run the models

```sh
python support.py
python strong.py 23
python strong.py 23 --residue
python strong.py 23 --signed
python test_signed.py --compare --reference ../examples/solution.csv
python strong.py 11 --seconds 5
python validate_digits.py --residue
python test_residue.py ../examples/solution.csv
python benchmark_digits.py --seconds 1.5
```

`support.py` needs only Python 3.10+. `strong.py` uses the same dependencies as `complete.py`. The command-line driver runs the line presolver only for first-count cases up to 10. Calling `strong.build` directly always constructs the MILP. Use `--universal` to permit spanning strips and select the full factorial grid. The flag `--residue` adds [three large-prime histogram restrictions](residues.md) at 23. Run the commands from this directory with the root requirements installed.

The exact presolver excludes counts 2–10. Its decisions are independent of HiGHS. For 11–23 these models have **not** reproduced the [upstream graph-search exclusion](https://github.com/platers/mondrian-problem/blob/9d2c7c69972b861fa1f1e8fc67d01ccae348d052/perfect/search/Minimum.md). A solver time limit gives no exclusion.

## Size and tests

| Model at 23 | Variables | Rows |
|---|---:|---:|
| [Original digit model](../complete.py) | 43,079 | 85,375 |
| Boundary sums, corners, bounds and symmetry | 46,259 | 91,328 |
| With the residue histograms | 48,357 | 91,705 |
| With [signed residues and wall choices](SIGNED.md) | 57,934 | 95,089 |

The `--signed` option replaces `--residue`. At 23 pieces the signed histogram counts for the active primes 13, 17 and 19 fall from 42,231, 181 and 22 to 3,109, 21 and 4 respectively. These counts measure local choices. The model also allows the case where every large prime is inactive. The 24-piece reference passes all 112,101 rows in the signed version.

The enhanced model passed an integer check of all 108,571 constraints on the 24-tile example. The large-prime switches are inactive there. A second test exercised all 626 active orientation and histogram combinations at 23 and rejected an invalid example. Extra rows can increase runtime. These tests check validity on specific assignments and give no speedup guarantee.

Two further ideas are separate from the digit model. The [prime 11 argument](central.md) restricts a possible corner at 23. The [width sieve](sieve/NOTES.md) splits candidate dimensions into 302,400 overlapping cases with at most 6,762 possible widths per case, compared with 713,702 on the unsplit square. Neither of these changes the full [graph exclusion](../proof/).

## First-count assumptions

A smallest width-distinct tiling with at least two tiles has no spanning tile. Removing such a tile leaves a smaller tiled rectangle on one or both sides. At least one would contain two or more tiles, since any single-tile side would repeat a spanning dimension. Rescale that remainder to contradict minimality.

The [factorial bounds](https://github.com/platers/mondrian-problem/blob/9d2c7c69972b861fa1f1e8fc67d01ccae348d052/perfect/Reductions.md) therefore allow the common grid F = k(k−2)! on both axes. For arbitrary, possibly nonminimal tilings the larger k! grid suffices. They also imply that the reduced denominator of any pairwise ratio of widths divides (k−1)!. We use both directions of this ratio bound.

## Exact line presolve

A horizontal line avoiding all seams meets tiles whose widths are distinct divisors of F²/k summing to F. Every width d satisfies F/k < d < F. The height is exactly F²/(kd), so traversing admissible widths in reverse order traverses admissible heights in increasing order. Use one label per width. The presolver enumerates candidate line patterns in increasing order, discarding pairs violating the ratio bound.

A line meets at most V−1 tiles, where V counts the different coordinates on its axis. Counting left and right tile endpoints gives 2k ≥ 4 + 3(V−2). Each boundary has at least two endpoints. At any internal cut at least three tiles must begin or end in total because exactly two would give equal heights by cross-sectional balance. Thus V ≤ floor(2(k+1)/3).

After transposition the x-axis has at most floor((k+3)/2) distinct coordinates. To see this, let T count T-junctions including boundary junctions, and C count four-way crossings. Tile corners give 4k = 4 + 2T + 4C. Each maximal straight internal seam has two ends, and each end accounts for one T-junction. Counting the four exterior lines gives at most T/2 + 4 = k + 3 − C distinct coordinates across the two axes. The transpose here only affects line presolve. The separate MILP can choose its orientation independently.

A horizontal and a vertical line avoiding seams must share **exactly one tile**. Their crossing point is in a unique tile, and every tile meeting both lines contains that point. The presolver branches on one missing incidence at a time, intersecting the opposite pool with exactly-one-hit patterns and retaining only ratio-compatible labels. When every known label has a line of each type and fewer than k labels are known, any completion must have a horizontal line containing a new label. These branches preserve every genuine solution.

At k labels the surviving patterns on those labels must contain disjoint opposite boundary lines in each direction. Also, if every surviving row through i contains j, tile i's vertical interval is contained in j's, so tile i cannot be taller than j. Columns give the analogous width test. A surviving branch would only show that these necessary tests did not suffice.

## Extra MILP rows

The digit products, carries and separation tests follow `complete.py`. The stronger model includes the following restrictions.

- Sort widths increasingly and heights decreasingly. Transpose to make the minimum width no larger than the minimum height. Reflect each axis so the narrowest tile's center is in the lower-left quadrant. These operations commute with normalization and preserve distinct widths. A supplied test witness is reoriented accordingly.
- Bound the least width and height from below by F/k, strictly in minimum mode.
- Detect exact boundary incidence with a final borrow bit. Linearize its product with the corresponding width or height digit. For each of the four sides, add these selected lengths by digit with carries and require sum F. Bound the number of incidences by the line counts above.
- For each corner require exactly one tile incident to its two adjacent sides.
- Optional additional cuts can be supplied via `strong.build(k, cuts=add_cuts)` in first-count mode.

The auxiliary values returned by `build` form a row-check assignment only when the caller supplies a witness. The solver receives no fixed solution. `validate_digits.py` independently tests bounds and every model row using integer arithmetic on the 24-piece reference. It checks first-count and universal modes, including an alternate digit base. A feasible assignment check is separate from a free solve and does not prove minimality.
