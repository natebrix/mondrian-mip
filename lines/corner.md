# Cross-axis cuts from signed corner cancellation

These cuts work on a board with fixed integer dimensions W and H. They restrict binary tile choices using only widths and heights. They need no candidate positions or seam graphs. The weight identity does not require equal areas. The implementation specializes to the common area A = WH/k.

Run `python corner.py` and `python test_corner.py ../examples/solution.csv`. The programs use only the Python standard library.

## The identity

For any functions f and g of the horizontal and vertical coordinates, write Δf(i) for f(right) minus f(left) of tile i, and Δg(i) for g(top) minus g(bottom). Then

$$
\sum_i \Delta f(i) \Delta g(i) =
(f(W)-f(0))(g(H)-g(0)).
$$

Subdivide every tile into unit cells. The mixed differences telescope over each tile, and the cell sum telescopes over the board.

Fix two moduli q and r, with **either** q dividing W **or** r dividing H. Take f and g to be indicators of residue classes modulo q and r respectively. The right side vanishes. Only tiles in the pool

$$
I=\{i:q\nmid w_i,\ r\nmid h_i\}
$$

can contribute. For each selected tile i in I, choose the right-end residue of i for f, and the top-end residue for g. The vectors a = Δg and b = Δf restricted to selected labels in I have entries in {−1,0,1} and satisfy

$$
a_i=b_i=1,\qquad
\sum_j a_j w_j=0\pmod q,\qquad
\sum_j b_j h_j=0\pmod r,\qquad
a\cdot b=0.
$$

To see the first congruence, use the identity with f(x) = x and the chosen g. The board term vanishes modulo q under either divisibility hypothesis. Omitted labels contribute zero modulo q. Swap axes for the second congruence. The last equality is over the integers, from the two indicators.

This gives a finite support test. Enumerate the width and height relations up to sign and check that each selected label lies in the intersection of the supports of at least one orthogonal pair. Each vector may be negated independently to make its entry at that label positive. The test allows a different pair for each tile, so a passing test leaves feasibility unresolved.

A singleton is impossible. With exactly two selected labels in the pool, the condition reduces to

$$
w_1\equiv s w_2\pmod q,\qquad h_1\equiv -s h_2\pmod r
\quad\text{for some }s\in\{-1,1\}.
$$

## From support tests to MILP rows

`projections` considers prime powers in the tile area with base prime at most k, skipping large pools. This is a choice of valid inequalities. There is no need to prove that the chosen moduli exhaust all possible tests. A pool here contains *candidate* labels. Test every subset of that pool as a possible intersection with the selected tiles. Repeated pools share one admissible-mask table.

For a positive index set P and a disjoint negative index set N, suppose that no admissible mask on the pool includes P and avoids N. Add

$$
\sum_{i\in P}x_i-\sum_{i\in N}x_i\le |P|-1.
$$

The function `cuts(W,H,k,widths,max_pool=7)` yields triples (P, N, upper) with zero-based indices into widths. Encode them in `line_mip.py` just after creating the binary label variables.

```python
from corner import cuts
for positive, negative, upper in cuts(model["W"], model["H"], k, widths, 7):
    terms = [(labels[i], 1) for i in positive]
    terms.extend((labels[i], -1) for i in negative)
    constrain(terms, -len(negative), upper)
```

The code emits inclusion-minimal conflicts within each pool and deduplicates exact repetitions. Larger pools grow exponentially. An alternative is to pick nonnegative weights on admissible masks summing to one, with each label's marginal equal to its binary selector.

## Small checks

All strict individual widths dividing A were candidates. Counts of masks are summed across overlapping pools up to seven labels. They do not count global combinations or unique layouts.

| Board | Tiles | Labels | Pools | After singleton test | After signed test | Conflict rows |
|---|---:|---:|---:|---:|---:|---:|
| 690 × 504 | 23 | 42 | 18 | 1,127 | 650 | 319 |
| 4,830 × 360 | 23 | 52 | 17 | 1,088 | 633 | 287 |
| 16,128 × 13,200 | 24 | 138 | 12 | 920 | 562 | 258 |

The first two boards illustrate local pruning at 23. No claim is made that these boards pass other necessary conditions. This does not settle the all-board lower bound. Tests cover all Boolean tables on up to three variables, 918 residue projections of small rectangular tilings, and every generated row on the 24-piece example.

## Separating cuts on large candidate pools

The accepted masks are closed under union. An orthogonal witness pair for any label in one mask extends by zeros to its union with another mask. This implies that an inclusion-minimal conflict has exactly one positive term. With no positive term, the empty mask is a feasible completion. With two or more positive terms, dropping a different one each time would produce feasible masks whose union contradicts the conflict.

This also gives a direct separation routine. Suppose U is the candidate pool for one modulus pair, and I is the current selected subset of U. If a label i in I has no orthogonal witness pair on I, no subset of I containing i can support it. Add the row

$$
x_i \le \sum_{j\in U\setminus I} x_j.
$$

Call `separate(W,H,k,widths,chosen,max_selected=7)` with the indices of an integer trial solution. The return format is identical to `cuts`. One can repeatedly solve the MILP and append these violated inequalities. The exponential part now depends on the number of selected labels in the pool, even if the universe is large. A cap merely omits some cuts. On the 24-piece board, the first 24 labels in increasing width order violate 99 distinct generated rows. The reference tiling satisfies all 99 and generates no violation itself.
