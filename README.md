# Finding a perfect Mondrian partition with mixed-integer programming

**The minimum is 24 pieces** when both rectangular board dimensions are free. The repository contains an integer-checked construction and a computer-assisted verification that every smaller count is impossible.

| Question | Method | Result |
|---|---|---|
| Can a MILP find the layout? | [Balanced seam configurations and exact packing](docs/model.md#1-practical-search-by-projection) | [24 tiles](examples/solution.csv) on a 16,128 × 13,200 board |
| Can a MILP recover it without the tuned `v` / `cut_factor` bounds? | [Global top-$\tau(A)$ divisor ranking and unrestricted wall-seam MILP](blind_search.py) | Recovers the 24-tile layout blindly from $k=19$ upward (rank #15 of $A \le 5 \times 10^6$ by $\tau(A)$; 2.44 s on `16128 × 6600`) |
| How far does the line MILP get with exact preprocessing? | [Primitive boards, line patterns and strip thickness](lines/) | 2–18 excluded across all rational boards. [Network flow at 18](lines/18/flow.md), [boundary checks at 14–17](lines/boundary/) and [Boolean proofs at 12–13](certificate/residual.md) |
| Can all smaller counts be excluded? | [Seam graphs and modular arithmetic](proof/) | 2–23 excluded across 5,598,751 graphs and 132,374,065 boundary choices |
| What about the original coordinate MILP? | [Symmetry, boundary sums and residue cuts](strengthening/) | Strengthened and tested on 24. The unrestricted solve at 23 remains open in this implementation. |
| Can convex barrier topology search discover layouts blindly? | [Log-barrier topology sweeps and rational-weight macro harvesting](barrier/) | Real distinct-width solution at $k=9$; flat unweighted rationality landscape; 31.7M rational-weight solves harvest 9,608 macros (0 MILP completions) |

The constructive MILP finds 24 nonsquare rectangles of area 8,870,400. It generates candidates without reading a layout or taking the board size as input. The known example informed its search bounds. The [coordinates](examples/solution.csv) reproduce [Freeman Slaughter's rectangular realization](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle) of the [platers pattern](https://github.com/platers/mondrian-problem).

The lower-bound calculation uses no geometry from that example. It reproduces the [published exclusion through 23](https://github.com/platers/mondrian-problem/blob/9d2c7c69972b861fa1f1e8fc67d01ccae348d052/perfect/search/Minimum.md) with a separate implementation of the same mathematical strategy. We formulate an integer program for each graph and eliminate every possible choice of the boundary edge using exact modular tests. This step relies on plantri and custom code. The separate line approach uses exact case splits and integer checks of MILP necessary conditions. A standalone MILP certificate through 23 remains open. See [the proof, input hashes and replay instructions](proof/) and [the recorded results](proof/results.txt).

## Reproduce the line-based lower bound

The [line proof](lines/) gives a different way to exclude smaller counts without generating a catalogue of full layouts or planar graphs. It uses local residue calculations, including a classification of seven-edge projections. It assumes neither a fixed aspect ratio nor any property of the known solution. To replay the extension beyond the [checks through 13](lines/#reproduce), use GCC, Python 3.10+ and the root requirements.

```sh
python lines/replay.py --jobs 3 --mip
python lines/board_audit.py --all
```

At 18, the census covered **1,066,008 boards**. After splitting on arithmetic choices and refining all large domains, 395,090 branches remained. The strip model places each label on one consecutive interval. It can be written as a unit-flow integer program. Searching its states with exact arithmetic excluded every branch. The [18-piece argument and counts](lines/18/) explain which parts were checked numerically and which used exact enumeration.

Omit `--mip` for an integer-only replay. Use `--k 18` to rerun just that count. The optional SciPy checks include 103 small instances of an independently formulated time-indexed MILP at the strip stage. HiGHS does not solve the full 18-piece census. The first open count for this approach is [19](lines/19/).

The board audit counts the initial domains through 23. The final domain has 125,582,400 primitive board pairs up to transposition **before** shape and pattern filtering. It has yet to be searched exhaustively by this method.

## Reproduce the construction

Use Python 3.10 or later in a virtual environment. SciPy includes the HiGHS solver. No commercial license is needed.

```sh
python -m pip install -r requirements.txt
python search.py --audit --csv found.csv --json found.json
python validate.py
```

The first command after installation searches counts 2 through 24. The second verifies the stored result, exercises the packing and rotation checks, reruns the successful model, and checks the assignment against every row of two larger MILPs. All solver inputs are generated locally.

For an interactive view, run `python explore.py` and open [the local solver](http://127.0.0.1:3000). Select a seam or click a tile to inspect its height equation. The controls run the solver again with different piece counts or a smaller seam bound. The diagram always shows the stored benchmark, so it remains available even if a new run finds nothing.

## How the constructive MILP works

A tile's horizontal interval determines its height once the area is fixed. At a vertical cut, **the heights of the tiles ending there must add up to the heights of the tiles starting there**. Tiles crossing the cut contribute equally on both sides and cancel.

<img src="examples/partition.svg" alt="In the 24-tile layout, green tile 8 meets orange tiles 9, 11 and 13." width="530">

At horizontal coordinate 6,888, tile 8 ends and tiles 9, 11 and 13 start. Their heights satisfy **4,800 = 1,152 + 1,536 + 2,112**. That entire local choice gets one binary variable.

1. Enumerate balanced groups of intervals. Discard any group containing an interval that has no possible match at its other end.
2. Use a binary MILP to choose mutually consistent groups. Each width may occur only once.
3. Stack the intervals using exact integer arithmetic. If a projection cannot be stacked, exclude it and solve again.
4. Reduce the coordinates along each axis, then find integer scale factors that avoid square tiles, square boards and rotated copies.

See the [model and search space](docs/model.md) for the equations, completeness limits and alternative approaches.

## Constructive search results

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
| `python blind_search.py --min-k 19 --max-k 28 --csv blind.csv` | Blind divisor-rich MILP search without `v`, `factorial(k//2)`, `width_factor`, or `cut_factor` (sieves top $\tau(A)$ across all $A \le 5 \times 10^6$). |
| `python frame.py --csv frame.csv` | Try a different MIP that completes a partially tiled board by signed corner cancellation. |
| `python complete.py 23` | Build the all-board model for the first feasible count and report its size. |
| `python complete.py 5 --universal --seconds 10` | Try the larger factorial-grid model on a small count. |

Additional experiments use the same Python environment.

```sh
python strengthening/strong.py 23 --signed
python strengthening/validate_digits.py --residue
python -I certificate/line_certificate.py certificate/ten.json
python -I barrier/barrier_probe.py
```

The first command builds the strengthened all-board model. The second checks its constraints on the known layout. The third replays a separate set of [Boolean proofs through ten pieces](certificate/) using only the Python standard library. The last runs the [convex log-barrier probe](barrier/), checking the $k=9$ real dissection and the 24-tile rationality landscape.

The second constructive approach also returns all 24 coordinates. The all-board model was validated on the published solution. Solving it at 23 remains a computational challenge. A time limit gives no lower bound.

## Sources

- [Strictly rectangular construction and scope of minimality](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/blob/main/minimality/README.md)
- [Graph reduction and reciprocal balance](https://github.com/platers/mondrian-problem/blob/9d2c7c69972b861fa1f1e8fc67d01ccae348d052/perfect/layouts/Layouts.md)
- [Factorial denominator bounds](https://github.com/platers/mondrian-problem/blob/9d2c7c69972b861fa1f1e8fc67d01ccae348d052/perfect/Reductions.md)
- [Earlier 42-piece square and Lean proof](https://github.com/skyho0526/perfect-mondrian-partition)
