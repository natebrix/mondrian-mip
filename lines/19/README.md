# Prospects for a 19-piece search

The exponent-gap recurrence gives **5,273,100** primitive boards up to transposition at 19, about 4.95 times the **1,066,008** at 18. The maximum candidate board product allowed by the separate prime exponents is 30,411,275,102,208,000, within signed 64-bit range. A board count is only the first stage of the search.

Run `python3 estimate.py 1000` to reproduce the counts and the two small samples in `report.txt`. Each sample draws 1,000 ordered board-exponent vectors uniformly with replacement and then orders the two dimensions. At 18 this slightly underweights the 96 square boards. The code uses fixed random seeds. All pool sizes below are conditional on having passed the stated stage.

| Stage | 18 | 19 |
|---|---:|---:|
| Boards with at least k eligible divisor labels | 892 | 966 |
| After initial pair test modulo 17, where relevant | 892 | 464 |
| After prime-profile pruning | 462 | 271 |
| Median remaining labels | 173 | 258 |
| 90th percentile remaining labels | 393 | 571 |
| 99th percentile remaining labels | 705 | 793 |
| Largest remaining pool sampled | 771 | 893 |
| Median candidates for the exceptional group at 11, when applicable | 101 | 151 |

This projects roughly 0.49 million boards at 18 and 1.43 million at 19 entering the larger arithmetic choices, about 2.9 times as many. These are sampling estimates. They do not estimate the number of terminal line systems or establish running times.

There is a rigorous bound on the label pool size before filtering. The exponent maxima give a multiple of every possible tile area, with 12,960 positive divisors. Every nonspanning width is strictly between W/19 and W. Scanning the sorted divisors, keep the longest consecutive block whose largest member is less than 19 times its smallest. No admissible board can have more labels than that block. This gives a safe capacity of **2,752** at 19, compared with 1,155 at 18.

## Applying the local cuts

1. **Filter at 17 before assigning bit indices.** At 19, when 17 divides W exactly two widths are divisible by 17, with heights coprime to 17. These two projected edges and the marked edge form a triangle by modular height balance. Thus the two widths sum to W and both heights agree with H modulo 17. Transpose when necessary. The sample's simple test retains the union of compatible pairs.
2. **Use the eight-exception systems at 11.** The number of sorted nonzero residue lists increases from 11,440 for seven labels to 24,310 for eight. Each solved candidate now has up to 255 nonempty subsets for transverse support, compared with 127 previously. The increased pool sizes compound this cost. Prioritize the existing contraction and fan arguments before expensive sequence enumeration, followed by the indexed equation search. At 13 use six exceptional labels.
3. **Handle the extra middle label at seven.** For board exponents $(1,0)$ the two width profiles are $(7,12)$ and $(14,5)$. For $(2,0)$ the profile is $(7,7,5)$ and for $(1,1)$ it is $(7,5,7)$. Include their transposes. The signed seven-unit tests still apply. With 14 ordinary labels and five exceptional labels, use the five-label slab systems over the field modulo seven. In the doubled case the exceptional widths are divisible by 49. Their endpoints are multiples of 49 by the usual translated balance argument with divisor 49. All 14 other heights vanish modulo seven. Seven of those labels have width divisible by seven exactly once. A height-subset test must include them, so a routine selecting ordinary labels solely by testing width coprime to seven is unsafe here. Skip the fan restriction unless its structural premise has been proved for this case.

## Generated systems for 19

Run `python tables.py --output systems19.jsonl`. The generator checks an integer example for the homogeneous width equations of each system. Those examples need only test the equalities. They need not have realizable heights. The resulting file represents local alternatives and gives no exclusion at 19.

| Prime | Exceptional labels | Residue lists | Systems | Derivation |
|---:|---:|---:|---:|---|
| 17 | 2 | 1 | 1 | Terminal contraction |
| 13 | 6 | 25 | 51 | Terminal contraction |
| 11 | 8 | 253 | 2,109 | Terminal contraction |
| 7 | 5 | 18 | 26 | Consecutive slabs in the fourteen-label case |

For the first three rows use [the contraction proof](../18/CONTRACTION.md). The eight-label case has at most six vertices in the quotient. For seven, only apply these five-label systems when there are exactly five heights that are units modulo seven and the opposite board dimension H is a unit. Write Q = 7 or 49 for the exact power dividing W. Use the [slab argument](../16/rare-five.md) with the following adjustment. All five exceptional widths are divisible by Q. For every nonzero residue c modulo Q, multiply the height balances at coordinates congruent to c by (x−c)/Q and sum modulo seven. Ordinary tiles have height divisible by seven. Every exceptional tile in that residue contributes the same nonzero A/Q. Since five is less than seven, all exceptional endpoints must be multiples of Q. Thus the normalized slab thicknesses have denominators prime to seven and the normalized widths reduce to the inverses of five times the height residues, since 19 is congruent to five modulo seven.

Each JSON line gives a prime, the sorted normalized height residues and a list of equations. A coefficient row multiplies (W, w₁, …, wᵣ) and must give zero. Order labels by residue and break ties consistently. The systems are alternatives. In a binary label-selection model one may enumerate the compatible label tuples, choose one with a binary indicator and equate each exceptional label's inclusion to the sum of indicators containing it. If the prime is absent there is no such restriction. The choice at seven must be conditional on its exponent profile.

The next search needs to join these alternatives with the other prime profiles and run the ordered-strip model on every resulting branch. The samples above do not measure the number of those branches.
