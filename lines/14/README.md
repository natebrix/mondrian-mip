# Exact line exclusion at 14 pieces

This test assumes the preceding exclusion through 13. It runs on all primitive rectangular boards and checks a necessary-condition relaxation of a tiling. It uses no user-selected grid. Evidence for the stronger published bound of 24 comes from a separate computation.

## Reproduce

Run from this directory using GCC with 128-bit integer support. The first command after compilation runs an integer-only search. The third command optionally solves the 21 residual programs with SciPy 1.9 or later, including the preprocessing again.

```sh
g++ -std=c++17 -O3 -march=native line14.cpp -o line14
./line14
./line14 --models | python sparse14.py
python ../board_audit.py --all
```

The search starts with 43,614 primitive board candidates up to transposition. The modulo-11 and prime multiplicity filters leave 3,406. Ordinary cross-support reaches a fixed point on 575 boards. The weighted line filter leaves 21. The final exact line search has no survivors. The audit recomputes the initial count by a separate recurrence. A successful integer run is a computer-assisted argument. It has no dependence on floating-point solver tolerances. For comparison, the 21 optional floating-point MILP runs also reported infeasibility. See `mip14-run.txt`. The reference SHA-256 digest of the 21-line `--models` export on Linux is `2f5fd283916f5ecd0a16f75d1a5f870e10f6be75acb94486b2107ff0697f8919`.

## Existing reductions

The primitive reduction, prime exponent gap inequalities, and exact enumeration of disjoint boundary pairs and intersecting line families are as in the 2–12 proof. The number of tiles is now 14, so only primes through 13 occur. The gap bound and the absence of spanning tiles exclude 13 as a factor of either primitive dimension. The implementation checks the board product and label-mask capacity before using them.

## Exceptional triples modulo 11

If 11 divides W, it divides W exactly once since W divides 14!. Primitivity means there is a tile of width coprime to 11. By the gap condition the number of such tiles is a positive multiple of 11, hence 11. If 11 also divided H, another 11 tiles would have height coprime to 11, disjoint from the preceding 11 because the tile area is divisible by 11. This is impossible. The opposite orientation follows by transposition.

Thus the 11 ordinary tiles have height divisible by 11. The remaining 3 have widths divisible by 11 and unit heights modulo 11. Project each of these exceptional tiles to its horizontal interval. Make each interval an edge between its two endpoints, carrying the height as a current from left to right. Add a marked edge of current H from W to zero. The currents balance at every vertex modulo 11 by comparing generic vertical sections just before and after that coordinate. All omitted tile currents vanish. No vertex can have degree one. Distinct widths exclude parallel ordinary edges, and no spanning tile can duplicate the marked edge.

A simple graph with four edges and minimum degree two on its nonisolated vertices is a four-cycle. The three ordinary edges form a path from zero to W. Its first and last edge point right. The middle edge may point either way. Write the widths as a, b for the outer two and c for the middle. Modulo 11 the outer heights both equal H, and one of two possibilities is necessary.

* All three heights equal H modulo 11, with a + b + c = W.
* The middle height equals −H modulo 11, with a + b − c = W.

The preprocessor keeps every exceptional label in at least one such triple. This is a relaxation, so no choice between alternative triples is necessary at this stage.

## Line cardinality and thickness

A row with r tiles has r + 1 distinct endpoint coordinates. At an interior endpoint the heights on the two sides differ, so some tile outside the row has an endpoint at that coordinate as well, by vertical height balance. At each of the outer endpoints another tile is needed since no tile spans the height. There are only 2(14 − r) endpoints of outside tiles, hence r ≤ 9. The column bound follows by transposition.

Fix a candidate row. Each transverse column intersects it in one tile i. The total horizontal length of all such columns in class i equals the width of i. Through any tile j, columns have combined horizontal length equal to the width of j. An upper bound on that width is the sum of widths of i over classes with some viable column containing j. A lower bound uses the classes with every viable column containing j. Any class member common to all columns in its class is mandatory. These bounds, the prime multiplicity constraints and line compatibility can be iterated until no further deletion. Columns and rows are treated symmetrically.

## Sparse MILP check

Each tile has a binary selection variable. Exactly 14 are selected, with a binary choice of one compatible multiplicity vector for each prime. Each horizontal line pattern has a nonnegative continuous thickness. Thicknesses sum to H, and the thicknesses through each tile sum to its height times its selection variable. The analogous column equations use W and the widths. For each pair of labels that can occur together on lines of both types, one binary variable forces zero shared thickness on one axis. On the other axis the smaller corresponding dimension bounds the shared thickness. A tiling supplies these variables by measuring its actual line sections. Infeasibility is therefore sufficient. The integer search separately uses the line-family conditions and shares the preprocessing.
