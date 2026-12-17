# A width sieve for a putative 23-piece minimum

This calculation bounds the size of each candidate domain at 23.
It covers nonsquare canvases and also the larger class with distinct oriented
widths and equal areas. It assumes there are no spanning tiles. In a smallest
example a spanning tile could be removed and the remaining parts slid together
to form a smaller example in the larger class. Anisotropic integer scaling then
eliminates all possible rotated repeats or squares.

Run `python3 sieve.py` for the main integer bounds and `python3 residue.py` for
the additional residue splits. Only the standard library is needed.
Both programs count candidate widths before placement. Run `python3 selfcheck.py` to check 82 representative subcases by direct filtering. The reference outputs are [counts.txt](counts.txt) and [residue.txt](residue.txt).

## Reciprocal balances and valuations

Normalize each axis to length one. Let w be a normalized width and h its
normalized height. Then wh = 1/23. Form a directed graph with vertical seams
as vertices and a left-to-right edge for each tile. Each edge has potential
difference w and current 1/w. At internal seams the outgoing and incoming
currents agree, and the terminals have net current +23 and −23. This follows
by summing tile heights. The analogous graph for h follows by transposition.
The graphs are simple because widths and heights each have no duplicates.
Vertical seams can be joined straight through crossings.

Fix a prime p. Write v for its valuation. For positive levels
0 < t1 < ... < tr of v(w), let Nj count the ordinary edges with v(w) ≥ tj,
and put t0 = 0. Then

    tj − t(j−1) ≤ v(Nj).

To prove this, restrict the graph to those Nj edges. In each connected
component choose a root and subtract that root's horizontal coordinate
from all coordinates in the component. Every resulting offset is divisible
by p^tj in the ring of rationals with p-unit denominator. Multiply each
vertex's balance by its offset and sum. Each retained edge contributes one
up to a common sign. For all omitted edges each endpoint's contribution is
divisible by p^(tj−t(j−1)), and so are the terminal terms. This proves the
inequality, also separately for every component.

The counts are distinct positive multiples of p. At the uppermost level,
multiply the current equations by p^tr and reduce modulo p. Every retained
edge carries nonzero current and all other currents disappear. In particular
this subgraph has no bridges. For p = 2 every vertex has even degree, and
every cycle has even length since its signed width sum is zero and each
width divided by 2^tr is an odd unit. Simplicity therefore forces Nr ≥ 4.
So the sum of the allowed valuation jumps omits the contribution v₂(2).

At least one tile at the top edge has v(w) ≤ 0 since those widths sum to 1.
Likewise at least one at the bottom does. They are different by nonspanning.
Thus N1 ≤ 21. If n counts the tiles with positive valuation, the maximum
positive valuation is bounded by

    Bp(n) = max(0, v_p(n!) − [p=2]).

The same proof holds with h in place of w. At p > 21 neither w nor h can
have positive valuation. For p = 23, v(w) and v(h) are therefore 0 and −1
in some order. They are in the same order for all tiles. Indeed, if any
width has valuation 0, restrict to edges at level 0 as above. Offsets are
p-integral, omitted currents are divisible by 23, and the terminal currents
are divisible by 23. The number of retained edges is divisible by 23, hence
all 23 are retained. Interchange axes as needed so v₂₃(w) = 0 throughout.

## From a single large grid to smaller shape domains

Choose W to be the least common denominator of the normalized widths, H₀
likewise for heights. Each vertex coordinate is a signed sum of widths along
a path from the boundary, so W also clears every horizontal coordinate.
The same holds vertically. The above proof gives W dividing 21!/2. For each
p ≤ 19 the exponent m of W is the greatest positive valuation of h, or 0
if none. When m is fixed, at least n₀ tiles have positive v(h), where

    n₀ = min { n ≤ 21 such that Bp(n) ≥ m }.

The number with positive v(w) is at most min(21,23−n₀) because the groups
are disjoint. The integer area A = WH₀/23 therefore has p-exponent at most

    m + Bp(min(21,23−n₀)).

Taking all prime maxima in the printed table gives A dividing 22!/4.
With W fixed, the displayed formula gives a slightly smaller cap D(W),
also a multiple of A. Stretch the vertical axis by D(W)/A. Every tile on the
resulting W by 23D(W)/W board has area D(W). Possible integer widths are
exactly the divisors d of D(W) with W/23 < d < W before additional tests.

A smaller width domain per case may still increase total runtime. The oriented
W branches overlap when unnecessary scaling is allowed. A MIP may impose
the horizontal gcd condition by requiring at least one selected width
indivisible by each prime dividing W. For the final rectangle, multiplying
all widths by one plus the board height makes all widths exceed all heights.

## Extra splitting at 19 and 11

At 19 a nonempty positive or negative group has 19 members at a single
level ±1. The other group is empty. If neither group is present, 19 is
absent from the reduced area. Otherwise use the axis whose normalized lengths
have valuation −1 on the 19 members. Its four remaining edges have valuation
0. Add the terminal edge with opposite current 23, and work modulo 19.
The 19 omitted currents vanish. Every surviving edge carries nonzero current
so there is no bridge. A simple bridgeless graph on these five edges must
be connected after discarding isolated vertices, and is a 5-cycle or a
diamond (a complete four-vertex graph minus one edge). All potential differences
on the surviving edges are 19-integral, so they can be reduced after a common
translation.

A degree-two ordinary vertex forces equal successive potential increments.
On the cycle the four lengths are ±1/4 modulo 19. If the distinguished edge
is the middle of a diamond then the four lengths are ±1/2. If it is an outer
edge, one remaining edge is in series with parallel paths of lengths one
and two. The series edge carries current 23, so its length is ±1/4. The
other lengths are ±3/4 and twice ±3/8. Up to sign, the three allowed
residue supports are {5}, {9}, {5,4,2}. The computation uses supports,
and could be strengthened further by exact multiplicities.

At 11 each nonempty positive or negative group has 11 members at a single
level. If both are present exactly one ordinary edge has valuation zero.
Contract all edges of positive valuation, summing the current equations
before reducing. Omit edges of negative valuation whose currents vanish
modulo 11. The terminal currents are nonzero and the remaining ordinary
edge is the only one that can join the two terminal components. Its length
is therefore ±1 modulo 11.

## References and scope

The reciprocal-network and factorial-denominator starting points are given
in [the graph reduction](https://github.com/platers/mondrian-problem/blob/9d2c7c69972b861fa1f1e8fc67d01ccae348d052/perfect/layouts/Layouts.md)
and [the denominator reduction](https://github.com/platers/mondrian-problem/blob/9d2c7c69972b861fa1f1e8fc67d01ccae348d052/perfect/Reductions.md).
The count and residue arguments here only provide necessary conditions.
The [reported lower bound through 23](https://github.com/platers/mondrian-problem/blob/9d2c7c69972b861fa1f1e8fc67d01ccae348d052/perfect/search/Minimum.md)
uses a separate full graph enumeration and lifting computation.

## Using the terminal signs

The simpler computation in `unsigned.py` ignores signs. Its result is
302,400 branches with at most 7,722 widths. The version in `residue.py`
retains signs forced by edges incident to the terminals. Orient each path
from the lower potential terminal to the higher one, which have real
potentials 0 and 1. Any edge directly leaving the first or entering the
last is increasing. Interior edges may go backwards.

* On a 5-cycle the two internal edges of the four-edge path may reverse,
  so the ordinary lengths belong to {5, −5} modulo 19.
* In a central diamond, both ordinary paths have length two, hence every
  edge touches a terminal. The only allowed residue is 1/2 = 10.
* In an outer diamond, the series edge touches a terminal. The direct
  edge and one of the two edges in the parallel part touch the other
  terminal. This gives {5, 15, 17, −17} since 3/8 = 17 modulo 19.
* At 11 the 11 positive-valuation edges form one connected component
  because each nonempty such component has edge count divisible by 11.
  This cannot contain both terminals because their difference is a unit.
  Therefore at least one terminal is uncontracted. The sole zero-valuation
  edge must touch it directly and has positive length 1 modulo 11.

If the test at 19 uses heights, a normalized width w corresponds to the
height 1/(23w) in residue arithmetic. The signed computation gives 302,400
branches, mean 3,964.78 widths and maximum 6,762. These counts only use
residue supports. Actual multiplicities can further restrict the MIP.

The shape sieve does not assign any position to a rectangle and does not
itself solve any of the resulting MIPs.
