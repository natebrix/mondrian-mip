# Large-prime contractions and boundary fans

The files `contract.py`, `exceptional_data.hpp`, `fast_exceptional.hpp` and `fan_projection.hpp` implement necessary conditions for a primitive equal-area partition of a W by H board with distinct widths, no spanning tile, and k = p + r with p prime and 0 < r < p. Orient the board so p divides W. The same argument applies after transposition.

## A single component

The prime-gap bounds give v_p(W) = 1. The tile width valuations include zero, and the count at zero is a positive multiple of p less than k, hence exactly p. If p divided H, there would likewise be p tiles with height indivisible by p. These groups would be disjoint since p divides the common area A = WH/k. This contradicts k < 2p. Therefore v_p(A) = 1 and p does not divide H.

Call the r tiles with width divisible by p **exceptional**. Each exceptional tile has height indivisible by p. Each of the other p tiles has height divisible by p.

In the horizontal seam graph, orient each ordinary edge upwards. Its height is the increase in vertical position and its width is the current. Current balances at each seam because the total lengths of the two sides agree. Close the graph with a marked edge from the top terminal to the bottom carrying current W. All current magnitudes are positive and different, including W, so a nontrivial cut cannot have one or two edges. The graph is connected by following decreasing heights to the bottom. There are no parallel ordinary edges, since equal endpoint heights would give equal tile heights, and no ordinary edge is parallel to the marker since no tile spans the height.

Retain just the p ordinary edges with heights divisible by p. In each connected component all vertex heights agree modulo p. Subtract the height of a root, divide by p, and multiply each current balance by this translated coordinate. Summing over the component modulo p removes all omitted edges and the marker because their currents are multiples of p. Each retained edge contributes A/p with the same sign, a nonzero residue. Thus the component edge count is a multiple of p. There is exactly one nonempty component.

Contract it to vertex 0. Every exceptional edge and the marker crosses two different vertical residues, so no loop is created. The quotient has r + 1 edges and minimum degree at least three by the cut bound. It has between two and floor(2(r + 1)/3) vertices. Only pairs involving vertex 0 can have parallel edges. For r ≤ 7 there are at most five vertices. This is a local enumeration after contraction and requires no planar embedding or enumeration of whole layouts.

## Generating the systems

By reflecting the board if necessary and labelling the noncontracted vertices, the bottom and top terminals may be taken to be (0,1) or (1,2). The function `quotients` lists all subsets of edges among the noncontracted vertices, excluding an extra edge parallel to the marker, then distributes the remaining ordinary edges between vertex 0 and the other vertices with all allowed multiplicities. The degree lower bounds include the marker.

Normalize vertex heights by H modulo p. The terminals have residues zero and one. Write a for the normalized height difference of an upward exceptional edge of width x. Dividing all currents by p and multiplying by H/(A/p) modulo p gives

    (x/p) H/(A/p) = 1/a,      (W/p) H/(A/p) = k = r modulo p.

The routine `residuals` tries all assignments to the remaining vertices and tests these balances. Reversing an edge negates its difference and reverses its incidence, so this modular test can use either reference direction. A parallel family needs only a count in each direction. All ordinary edges of an uncontracted bottom terminal point outwards, and all those of an uncontracted top terminal point inwards. This justifies the orientation restrictions.

A generic vertical line traverses a path from the bottom to the top in the original graph. After contraction its binary incidences on the exceptional edges satisfy current balance with marked value one. Every exceptional tile appears on some lines and is absent on others. Any two exceptional tiles have distinct widths, so their binary columns cannot agree for all lines. The generator tests all binary balanced vectors, retaining an orientation only if its columns are pairwise different and nonconstant. Considering the full family of vectors preserves the true orientation.

The exact width equations are the ordinary current balances with the reverse marker in column zero. Delete the redundant row at vertex 0, order variables by increasing normalized height residue, and try every order within ties. Elimination from the last column towards the first produces equations with the last nonzero coefficient equal to one. The generator checks the pivots and every stored coefficient. Thus the search can determine one width from earlier choices without rounding. It deduplicates identical systems.

| p | r | Sorted residue lists | Systems |
|---|---|---|---|
| 11 | 5 | 9 | 11 |
| 11 | 6 | 27 | 72 |
| 13 | 5 | 7 | 7 |
| 11 | 7 | 74 | 267 |

For a single equation the fast lookup joins two groups of labels by exact complementary sums. For several equations it uses signed sums of the given rows with coefficients of magnitude at most one to select a short relation among the remaining variables. Its final unassigned variable is then determined. The original equations are checked at the end. Equal-residue variables are taken in increasing candidate-index order, consistent with the permutations in the generator. The hash table compares exact keys. An arithmetic guard switches to the reference routine with signed 128-bit intermediates when (r + 1)W exceeds signed 64-bit range.

## Why the fan projection is necessary

At least one terminal lies outside vertex 0, since their vertical residues differ. Every tile at this boundary is exceptional. The widths of the incident tiles form a **fan** F with sum W. A generic vertical line meets exactly one member of F. The code tries every subset of the r exceptional labels with this width sum, which includes the actual fan.

For any column let M denote the exceptional labels it meets. Since p does not divide H, M is nonempty. The gap H minus the sum of their heights is nonnegative and a multiple of p. It is the sum of heights of some of the other p labels. The bitset recurrence starts with sum zero and for each available nonexceptional label ORs in a shift by its height divided by p. Processing words in descending order uses a label at most once. All true column gaps are present. When floor(H/p) exceeds 65,535, the code skips this reachability condition. For each candidate fan consider only masks intersecting it exactly once.

For each exceptional label i, take the union and intersection of masks containing i. Every real column through i is among these masks. Hence the fan members in the union must have total width at least the width of i. The fan members whose every mask includes i have total width at most the width of i. If every mask containing i also contains j then the width of j is at least that of i. If no mask contains both, their widths add to at most W. These tests also exclude a missing label through the first upper bound.

Finally, for each available nonexceptional label e, collect all fan members compatible with a mask whose gap still has a reachable remainder after subtracting the height of e. If e occurs, this union must cover its whole width. At least p available labels must satisfy the bound. Allowing e again in the bitset can only add possible remainders. A real set of labels therefore passes this test. No surviving candidate alone certifies a partition.

## Checks

Run these commands in the directory containing the headers. The independent audit is optional.

```sh
python3 contract.py
c++ -O3 -std=c++17 test_exceptional.cpp -o test_exceptional
./test_exceptional < witness.txt
c++ -O1 -std=c++17 audit_contraction.cpp -o audit_contraction
./audit_contraction
```

The generator forms a witness for each system by summing all binary balanced vectors with successive powers of two as weights, then multiplying by p. Distinct nonconstant binary columns give distinct positive widths less than the span. Normalized residue representatives serve as synthetic heights. These samples exercise the algebraic lookup. They do not claim equal area or tileability. The lookup test also compares both implementations with direct tuple enumeration on 100 deterministic pools per parameter pair.

The independent audit forms every labelled quotient as a multiset of edges and tries all marker positions, directions and ordinary edge orientations. It independently tests the modular and binary balances. For every order within equal residues, it checks that some rule holds on every balanced binary vector. Those vectors include all actual vertical lines, whose horizontal thicknesses sum to W and recover each exceptional width. Thus this audit checks coverage without ever using elimination.

The audit tested all 357 systems. For p = 11 and r = 7, it covered 800 labelled graph and marker choices, 560 potential assignments, 3,444 oriented cases and 46,056 orders. For p = 13 and r = 5, the corresponding counts are 30, 14, 46 and 392.
