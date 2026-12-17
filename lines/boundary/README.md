# Checking the last boards by their first two rows

A second implementation reads the residual board models, checks integer thickness bounds in both directions and tests whether the surviving boundary choices can occur together. It shares the initial board and line enumeration with the primary search. Its exact conclusions are conditional on that enumeration, the no-spanning reduction and the prime-count arguments.

The optional MILP uses the same candidate boundaries and continuous line thicknesses. It provides a numerical cross-check. The integer result is sufficient without any optimizer.

## Replay

Run `python ../replay.py --export .` from this directory for the full integer replay. To check just the resulting JSON lines again, run

```sh
g++ -O3 -std=c++17 edge_support.cpp -o edge_support
python3 -I edge_replay.py --k 14 < models14.jsonl
python3 -I edge_replay.py --k 15 < models15.jsonl
python3 -I edge_replay.py --k 16 < models16.jsonl
python3 -I edge_replay.py --k 17 < models17.jsonl
```

The exact replay needs C++17 and Python 3.10 or later. The optional optimizer uses SciPy 1.9 or later.

```sh
python3 edge_replay.py --k 15 --mip < models15.jsonl
python3 edge_replay.py --k 16 --mip < models16.jsonl
python3 edge_replay.py --k 17 --mip < models17.jsonl
python3 edge_positive.py --mip < ../../examples/solution.csv
```

The replay checks the number of distinct boards, tile dimensions, line sums and exponent count vectors. The current implementation uses 64-bit masks with at most 63 candidate labels. This suffices on the residual exports, after removing unused labels in the 15-piece stream. It fails explicitly on larger input.

| Tiles | Boards | Geometrically compatible opposite pairs across both axes | Boards surviving the exact check |
| ---: | ---: | ---: | ---: |
| 14 | 21 | 3,638 | 0 |
| 15 | 55 | 93,960 | 0 |
| 16 | 6 | 491 | 0 |
| 17 | 31 | 51,882 | 0 |

Recorded runs with optimizer presolve disabled are available for [14](off14.txt), [15](off15.txt) [16](off16.txt) and [17](off17.txt).

## The integer check

A row is the set of tiles met by a horizontal line avoiding tile edges. For a column use a vertical line. Every actual row and column have exactly one common label.

1. Take a row immediately inside the top boundary. Its widest tile has the unique smallest height. At the first change, only that tile leaves the row. It must be replaced by at least two new tiles, since one replacement would have the same width. This gives all candidate pairs of outer and first interior rows.
2. A boundary choice fixes each tile on its two rows at a known distance from the top, either zero or the height of the first tile to disappear. Apply the same observation from the bottom. Opposite boundary rows share no tile. Whenever the choices share any other label, its two distances plus its height must equal the board height.
3. For a proposed boundary, retain transverse patterns meeting both rows exactly once. Repeat for pairs of proposed opposite boundaries, requiring a crossing with each of the four rows. In either case each retained pattern must fit the available labels and the prime profiles together with the required labels.
4. Group transverse patterns by their unique tile $i$ in the first interior row. Their combined thickness in group $i$ must be the width $w_i$. An empty group is impossible. If every pattern in a group contains $j$, label $j$ is required. For any used label $j$ its width is at least the sum of $w_i$ over such groups and at most the sum over groups where some pattern contains $j$. These integer bounds remove labels that cannot occur. Repeat them and the profile checks until no further change.
5. Repeat with the two axes interchanged. For a surviving horizontal and vertical choice to coexist, each of the four horizontal patterns must meet each of the four vertical patterns in exactly one tile. Their required labels must fit the intersection of their available pools and its prime profiles.

The local propagation only removes impossible labels or forces necessary ones. Every actual tiling supplies an admissible pair on each axis, so a failure to find a compatible combination is conclusive. On the 720 × 720 board at 16 pieces, each direction separately leaves one pair. The last test excludes their combination.

## Boundary MILP

For one axis let $D$ be the board length, $d_i$ the corresponding tile lengths, $q$ an opposite pair of boundary choices and $C_q$ the compatible transverse patterns. Each option has a required label set $M_q$ and an available set $A_q$ computed from its two individual boundaries. The mixed-integer formulation gets these options **before** applying the joint thickness bounds. With more than 12 crossing patterns for an option the implementation also applies the prime-count tests to reduce its size. Shorter lists bypass this extra presolve. This threshold affects speed alone.

Use binary variables $x_i$ to select labels, $y_q$ to choose one option, and nonnegative continuous thicknesses $t_{qc}$. Require

$$
\sum_i x_i=k,\qquad \sum_q y_q=1,\qquad
\sum_{q:i\in M_q} y_q\le x_i\le \sum_{q:i\in A_q} y_q.
$$

For each prime select one allowed exponent count vector by binary indicators. The number of selected labels in each exponent bin must equal the corresponding entry of the chosen vector. The remaining constraints are

$$
\sum_{c\in C_q}t_{qc}=D y_q,\qquad
\sum_q \sum_{c\in C_q:i\in c}t_{qc}=d_i x_i.
$$

A real tiling supplies the variables by measuring its transverse strips. Inactive boundary options have zero thickness. HiGHS tests the axis with fewer nonempty options. When one axis has no option, the exact test already excludes the board. The other axis can still be feasible, as on 672 × 180 at 16 pieces.

At 17, the MILP fixes an option to zero if its transverse patterns fail to cover the required labels or fewer than 17 available labels occur in their union. This follows from positive dimensions in the thickness equations. Two boards had no admissible pair on either axis. The remaining 29 MILPs were infeasible.

## Positive regression and solver caveat

The separate positive test derives both line families from the known 24-piece CSV, including its transpose. It requires the exact checker to retain them. With `--mip` it constructs an explicit integer assignment from the measured strips and checks every variable bound and linear constraint before calling the optimizer on both axes.

With SciPy 1.17.0 and bundled HiGHS 1.8.0, enabling solver presolve produced a false infeasibility report for one orientation of this verified assignment. The compact MILP therefore disables optimizer presolve. The positive checks pass with that setting. The integer exclusion uses no floating-point result or known solution data.
