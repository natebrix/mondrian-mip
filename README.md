# Finding a perfect Mondrian partition with mixed-integer programming

The search finds **24 nonsquare rectangles** of area **8,870,400** on a **16,128 × 13,200** board. It starts at two pieces and generates candidate tile dimensions and positions without reading a solution or taking the board size as input.

The resulting [coordinates](examples/solution.csv) reproduce [Freeman Slaughter's rectangular realization](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle) of the [platers 24-piece pattern](https://github.com/platers/mondrian-problem). The known example informed the search bounds. The **global minimum of 24** relies on the [upstream computer-assisted exclusion through 23](https://github.com/platers/mondrian-problem/blob/9d2c7c69972b861fa1f1e8fc67d01ccae348d052/perfect/search/Minimum.md). This repository establishes feasibility independently and searches a restricted family for smaller examples. It does not rerun the global exclusion.

## Run it

Use Python 3.10 or later in a virtual environment. SciPy includes the HiGHS solver. No commercial license is needed.

```sh
python -m pip install -r requirements.txt
python search.py --audit --csv found.csv --json found.json
python validate.py
```

The first command after installation searches counts 2 through 24. The second verifies the stored result, exercises the packing and rotation checks, reruns the successful model, and checks the assignment against every row of two larger MILPs. All solver inputs are generated locally.

For an interactive view, run `python explore.py` and open [the local solver](http://127.0.0.1:3000). Select a seam or click a tile to inspect its height equation. The controls run the solver again with different piece counts or a smaller seam bound. The diagram always shows the stored benchmark, so it remains available even if a new run finds nothing.

## The idea

A tile's horizontal interval determines its height once the area is fixed. At a vertical cut, **the heights of the tiles ending there must add up to the heights of the tiles starting there**. Tiles crossing the cut contribute equally on both sides and cancel.

<img src="examples/partition.svg" alt="In the 24-tile layout, green tile 8 meets orange tiles 9, 11 and 13." width="530">

At horizontal coordinate 6,888, tile 8 ends and tiles 9, 11 and 13 start. Their heights satisfy **4,800 = 1,152 + 1,536 + 2,112**. That entire local choice gets one binary variable.

1. Enumerate balanced groups of intervals. Discard any group containing an interval that has no possible match at its other end.
2. Use a binary MILP to choose mutually consistent groups. Each width may occur only once.
3. Stack the intervals using exact integer arithmetic. If a projection cannot be stacked, exclude it and solve again.
4. Reduce the coordinates along each axis, then find integer scale factors that avoid square tiles, square boards and rotated copies.

See the [model and search space](docs/model.md) for the equations, completeness limits and alternative approaches.

## Reproduced results

The [reference run](examples/run.json) with Python 3.12, SciPy 1.17.0 and NumPy 2.3.5 took about 13 seconds on the test machine. Timing varies by system.

| Stage | Result |
| --- | ---: |
| Parameter pairs tested | 362 |
| Fewer than the requested number of widths | 65 |
| No supported configuration at the left boundary | 206 |
| MILPs solved and cross-checked by integer traversal | 91 |
| Binary variables in the successful MILP | 9,259 |
| Constraints in the successful MILP | 2,354 |
| Pairs checked for interior overlap | 276 |
| Coordinate cells checked for exact coverage | 156 |

The exact traversal shares the candidate generator and packing check with the MILP. It cross-checks the solver decisions within that finite model. The successful projection stacked on the first try.

## Experiments

| Command | Purpose |
| --- | --- |
| `python search.py --max-k 23 --audit` | Repeat the restricted search below the known optimum. |
| `python search.py --min-k 24 --max-k 24 --audit` | Run just the 24-piece search. |
| `python search.py --help` | Change the denominator, coordinate and seam bounds. |
| `python frame.py --csv frame.csv` | Try a different MIP that completes a partially tiled board by signed corner cancellation. |
| `python complete.py 23` | Build the all-board model for the first feasible count and report its size. |
| `python complete.py 5 --universal --seconds 10` | Try the larger factorial-grid model on a small count. |

The second constructive approach also returns all 24 coordinates. The all-board model was validated on the published solution. Solving it at 23 remains a computational challenge. A time limit gives no lower bound.

## Sources

- [Strictly rectangular construction and scope of minimality](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/blob/main/minimality/README.md)
- [Graph reduction and reciprocal balance](https://github.com/platers/mondrian-problem/blob/9d2c7c69972b861fa1f1e8fc67d01ccae348d052/perfect/layouts/Layouts.md)
- [Factorial denominator bounds](https://github.com/platers/mondrian-problem/blob/9d2c7c69972b861fa1f1e8fc67d01ccae348d052/perfect/Reductions.md)
- [Earlier 42-piece square and Lean proof](https://github.com/skyho0526/perfect-mondrian-partition)
