# Exceptional tiles at 17 pieces

These are necessary conditions for a primitive, equal-area tiling with distinct widths and no spanning tile. They apply when the number of tiles is $k=p+r$ with $p$ prime, $2\le r<p$, and $p$ divides a board dimension. Use that dimension as the width $W$, and call the other one $H$.

| Tiles | Prime | Exceptional tiles | Sorted residue lists | Lists surviving | Exact systems |
| --- | --- | --- | --- | --- | --- |
| 17 | 11 | 6 | 5,005 | 63 | 163 |

Include `exceptional.hpp` alongside `exceptional_data.hpp`. The following call selects exceptional subsets for 17 pieces when 11 divides the width.

```cpp
exceptional<11,6>(x, y, W, H, [&](std::array<int,6> ids) {
  // Keep this combination of candidate tile labels.
});
```

The inputs are vectors of candidate widths and heights with distinct widths and strictly positive dimensions smaller than the board on their respective axes. The callback receives zero-based indices sorted by normalized height residue and then by index. A subset can be reported more than once if it satisfies multiple systems.

## Why the test is necessary

The exponent gap bounds give $v_p(W)\le v_p(k!)=1$. As $p$ divides $W$ and the area exponent is positive, the smallest occupied width exponent is zero followed by a positive exponent. The number of widths coprime to $p$ must therefore be a positive multiple of $p$ less than $k$, hence exactly $p$. If $p$ divided $H$, the same argument would give another $p$ tiles with heights coprime to $p$. These two groups are disjoint since $p$ divides the common area $A$. This would require at least $2p$ tiles. Thus $p$ does not divide $H$ and $v_p(A)=1$. Call the remaining $r$ tiles exceptional. Their widths are divisible by $p$ and their heights are coprime to $p$.

For each exceptional tile set $a_i=h_i/H$ in the field of residues modulo $p$. The other tiles have heights divisible by $p$, so each generic vertical line meets a subset of exceptional tiles with residue sum one. Scan from left to right, compressing consecutive identical subsets into slabs. Write $m_s$ for the binary incidence vector in slab $s$.

* Each exceptional tile occupies a nonempty consecutive interval of slabs. The extreme masks are disjoint since no tile spans the board. Two tiles cannot start and end together since their widths would agree.
* Each change between masks needs at least two exceptional endpoints, since every normalized residue is nonzero and the two residue sums agree. At least one endpoint also occurs at each board edge. The $2r$ endpoints therefore allow at most $r$ slabs.

The generator tries all sorted residue lists and all compatible sequences up to this length. It tracks still-active labels by their starting slab, allowing at most one label per group to leave at a given change. With $j$ slabs already considered there are at most $r+1-j$ future exits including the far board edge. A larger group cannot be completed. Future masks must omit all labels that have left, cover all unseen labels and allow an ending mask disjoint from the first.

All exceptional horizontal endpoints are multiples of $p$. Fix a nonzero residue $c$ and consider each horizontal coordinate $x$ congruent to $c$. The sum of the heights of tiles ending there equals the sum starting there, by the lengths covered just before and just after the coordinate. Multiply each balance by $(x-c)/p$ and add. Ordinary heights vanish modulo $p$. Both endpoints of each exceptional tile meeting this residue contribute together $A/p$ up to a common sign. This is a unit modulo $p$ and there are fewer than $p$ exceptional tiles, so no such endpoints exist.

Thus any slab thickness $t_s$ is divisible by $p$ and $t_s/W$ has a well-defined residue. The exact width relation is

$$
(1,w_1/W,\ldots,w_r/W)=\sum_s(t_s/W)(1,m_s).
$$

Here $w_i/W=H/(k h_i)$, so reduction modulo $p$ puts the vector with leading 1 and remaining entries $(r a_i)^{-1}$ in the modular row span of the augmented masks. The generator checks this for the full set of allowed masks and for the masks of each candidate sequence. Row order and repetitions do not change the row span, so checking each distinct set once is sufficient.

Over the rationals the same width relation implies that $(W,w_1,\ldots,w_r)$ annihilates the nullspace of the augmented masks. Exact elimination gives the equations in each generated system. Each equation has final nonzero coefficient 1, checked by the generator. The helper uses each equation to look up a forced width by its unique value. The test discards other geometric conditions, including the positivity of recovered slab lengths, so survival alone does not establish tileability.

## Accelerated evaluation

The census calls `fast_exceptional<11,6>` on these same systems. For a single independent equation, split six labels into two ordered triples and join by exact partial sums. Preserve the ordering of equal-residue indices across the two halves. For higher rank, the routine forms signed sums of the original equations, retaining coefficients in the range −1 through 1. Each equation with just one unknown remaining determines its width directly. Otherwise the routine branches on an unassigned label. Ordering the choices within equal-residue groups and allowing enough indices between known positions preserves every solution. Before returning a tuple, the accelerated higher-rank search verifies all the original equations. The small synthetic tests compare the accelerated and ordinary routines to direct evaluation.

## Reproduce

Use Python 3.10 or newer without packages and a C++17 compiler supporting signed 128-bit integers.

```sh
python generate.py
g++ -std=c++17 -O3 -Wall -Wextra -Werror test_exceptional.cpp -o test_exceptional
./test_exceptional < witness.txt
```

The generator writes `exceptional_data.hpp` and `witness.txt`. The C++ test compares indexed lookups with direct equation evaluation on 100 synthetic pools per case and on one input per system. Synthetic slab lengths are powers of two scaled by $p$, producing distinct widths. The synthetic heights encode the normalized residues. These are tests of the filter only.
