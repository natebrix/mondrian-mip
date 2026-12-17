# Excluding 15 pieces by exact line and residue cuts

Assuming the exclusion of 2 through 14 pieces, this program excludes 15 pieces on **every rational rectangular board** with equal-area tiles of distinct widths. Consequently the strict rectangular problem requires at least 16 pieces. No board dimensions, geometric templates, cut denominators or known layouts are supplied to this calculation.

## Reproduce

Use GCC with 128-bit unsigned integer support. Keep the shared header in `../common/`. The two small audits need Python 3.10 or later.

```sh
g++ -O3 -std=c++17 -march=native line15.cpp -o line15
./line15
python ../board_audit.py --all
python residue_cuts.py
```

The program uses integer arithmetic. Its main test is a necessary-condition relaxation of the tiling problem. It stops if a mask, power or board area exceeds capacity. It would return a nonzero exit status for an unresolved case. This is a reproducible computer-assisted argument, without proof-assistant certification.

| Stage | Remaining boards |
|---|---:|
| Primitive board dimensions up to transposition | 210,608 |
| Initial shape filters | 12,784 |
| Prime-sensitive label tables | 932 |
| Both row and column patterns | 368 |
| Bounds on line thickness | 55 |
| Opposite boundary transitions | 0 |

The optional command `./line15 --models` emits one JSON object per board reaching the last 55 cases, before the boundary test. The export includes each board's possible widths, prime profiles and surviving row and column patterns. Every listed width occurs on at least one row and one column. The final exact rejection is implemented in [the shared projection code](../common/projection.hpp). The reference SHA-256 digest of the 55-line export on Linux is `515b2dce8c076d8d0cd0f4b681246ad9f1c2a1f6b92e3e85dd3814bb7339116b`.

## Board reduction

Use the primitive-board and prime-gap argument from the 2–12 proof. Primitivity means that both the widths and the heights have gcd one. A tiling with a spanning tile would contain a smaller tiled rectangle, impossible under the hypothesis. As before, each dimension divides the factorial of the tile count. The program tries every prime through 15, every allowed pair of board exponents, and all multiplicity vectors consistent with the gap inequalities. The audit recomputes the number of boards independently by bottom-up reachability and counting transposition orbits.

## Two or four exceptional tiles

Take p = 13 or 11 dividing W. Otherwise transpose as necessary, or skip the test if neither dimension is divisible by p. Since 15! contains one copy of p, the width exponent of W is one. The gap bound forces exactly p tiles to have width coprime to p. If H were divisible by p, another p tiles would have heights coprime to p, impossible since those two groups are disjoint. Thus H is a unit modulo p.

The 15 − p remaining tiles have widths divisible by p and heights coprime to p. These are the exceptional tiles. Project their widths to edges between the two horizontal coordinates of each tile and orient each edge to the right. Insert an extra marked edge from W back to zero. The currents are tile heights on the ordinary edges and H on the marked edge. Generic vertical sections give current balance at every vertex modulo p, since all omitted heights vanish modulo p.

Every edge carries nonzero current, so the degree at every nonisolated vertex is at least two. The graph is simple by distinct widths and the absence of spanning tiles. With three edges, the only possibility is a triangle. With five, the possibilities are the five-cycle and the diamond (the complete graph on four vertices with one missing edge). A disconnected graph would require at least six edges.

Normalize each current by H modulo p. Write the common area as A. A tile of exceptional width w and normalized current c satisfies
\[
(w/p)c \equiv (A/p)/H \pmod p.
\]
In particular equal or opposite currents give equal or opposite reduced widths modulo p.

* **Cycle.** The ordinary path from zero to W has signed lengths summing to W, with the first and last positive. Each height divided by H is congruent to its corresponding path sign.
* **Diamond with the marked edge shared by both triangles.** The remaining edges are two paths, each of two positive lengths adding to W. Within each path, the two currents agree modulo p. Since each path has reduced total length W/p, the displayed identity implies that the currents of both paths agree. Each normalized current is therefore 1/2.
* **Diamond with the marked edge on just one triangle.** The remaining network has a series length a with normalized current 1, followed by two parallel paths spanning distance b = W − a. Reverse the board if needed. One path is direct. The other consists of lengths c and d with c ± d = b, where c is adjacent to the far terminal. The two signed currents along this path agree. Therefore its two signed reduced lengths agree modulo p. Their sum is b/p, so this path carries twice the direct current. The direct current is 1/3, the terminal current on the two-edge path is 2/3, and the other current is ±2/3.

The functions `rare` and `rare_table` check these alternatives by exact signed length sums and modular current tests. Every real choice survives both passes. The first pass retains individual labels, and the second keeps complete compatible groups.

## Smaller primes

The [signed residue argument](residue-cuts.md) proves the conditions for groups of exactly p unit widths or heights, for p = 3, 5 or 7. It also proves the special corner restriction at 7. Run `residue_cuts.py` to audit the finite residue classifications. At 7 the applicable seven-tile group is mandatory whenever its board dimension is divisible by 7. The code applies the 3 and 5 tests only if all surviving profiles require exactly that many unit lengths on the axis in question.

## Why the table propagation is safe

A table has a domain D of labels and options T within D. For an actual set U of 15 tiles, the intersection of U with D must be an option. The denominator profiles specify necessary counts of tile labels in prime-exponent classes. `possible` filters a pool of labels by asking whether, with a prescribed subset mandatory, a count profile can still be completed. This is the same test as in the earlier line search.

Each option has its own pool of labels that might coexist with it. Its members are mandatory, every other label in its domain is forbidden, and no candidate incompatible with one of its members is allowed. For a pair of tables, the intersection of the two option pools must support both mandatory sets. If this holds, retain the resulting candidate pool in the union of supports for each of the two options. For any actual tiling its actual option pair witnesses support for every one of its labels.

`mates[i]` is a mask of labels that might coexist with i. For a table containing i, any tiling using i must choose an option containing it. Replace its compatibility mask by the intersection with the union of the supports of those options. Make removals symmetric. A pair involving a genuine tiling cannot be lost. The four-round limit and the omission of option-pair tests above 50,000 pairs only save time. They can leave extra candidates but never discard a valid tiling.

## From labels to lines

Every row or column must sum to the relevant board dimension and contain mutually compatible labels. As in the 14-piece proof, r tiles along a line require r + 1 endpoints of other tiles. This implies 3r ≤ 2k − 1 and hence r ≤ 9. The program enumerates all such subsets and applies the profile checks. It then uses the [line-thickness and opposite-boundary tests](projection.md), which independently reject all remaining candidates with integer arithmetic. A survivor would require further checks.
