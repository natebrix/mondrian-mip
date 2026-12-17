# The 16-piece filter at seven

Write W,H for primitive dimensions and x,y for tile dimensions.
Suppose W is divisible by seven. For a group of exactly seven tiles with
7 not dividing x, the following tests work even if 49 divides W.

Take the horizontal seam graph. On its seven unit-current edges, the net
current modulo 7 vanishes at every vertex since all omitted currents and
the boundary current W vanish. Each connected component contains a
multiple of seven edges by the following calculation. Reduce its translated vertical coordinates divided by the exact power of seven in A modulo seven. Multiply the balance at each vertex by this value and add. Each edge contributes the same nonzero constant, namely A divided by its full power of seven, up to a common sign. Thus this
group is connected. It has no bridges and has minimum degree at least two.
It is simple since equal lengths would violate distinctness. Divide its
vertical coordinates, after subtracting one root, by the exact power of
7 in A. Each edge difference after division is a unit. Modulo 7 the
potential difference on an upward edge is proportional to 1/x with the
same proportionality constant throughout.

For some nonzero scale modulo 7 group the scaled x residues by ±1, ±2,
±3. In each group V1, V2, V3 keep the actual y multiplied by its residue
sign. A simultaneous change of sign has no effect. At least one of the
following alternatives is necessary.

| Group sizes | Signed lengths |
|---|---|
| 7,0,0 | Sum of V1 is zero |
| 6,1,0 | Sum of V1 plus twice the sum of V2 is zero |
| 4,1,2 | Sum of V1 equals the sum of V2 and minus the sum of V3 |
| 4,3,0 | Split V1 into two pairs, each summing to minus the sum of V2 |
| 6,0,1 | Split V1 into three pairs, each summing to minus the sum of V3 |

Run `python3 verify_seven.py` to check these identities as linear forms
in arbitrary seam positions, after finding the allowed residue patterns.
A simple graph with seven edges and minimum degree two has 5, 6, or 7
vertices. At seven vertices connectivity forces a cycle. For five and six
vertices the script tests every subset of seven edges on labelled vertices
with degrees in descending order. It sets the first directed potential
difference to one and checks every other potential modulo 7. No drawing,
embedding or enumeration of 16-piece layouts is required.

## How the alternatives enter the search

The gaps in the [board proof](../README.md) restrict the two board exponents at seven to these
cases and their transposes, besides absence of seven.

* (1,0). Either seven unit widths form a septet as above or fourteen
  widths are units and the two nonunits sum to W.
* (2,0). The three occupied levels have counts 7,7,2. Require the unit
  septet and require the two widths divisible by 49 to sum to W.
* (1,1). The occupied levels have counts 7,2,7. Apply the septet filter
  on both axes.

For the two-piece sum, contract the components of the 14 edges with
height divisible by seven. They are induced components. The only two
uncontracted ordinary edges cross residue classes, and the marked edge
joins the terminals in different classes. There is no one- or two-edge
cut since the current magnitudes, including W, are distinct. Therefore
this contraction leaves exactly two vertices with three parallel edges.
The two ordinary widths sum to W. They cannot enter with opposite signs
since both are smaller than W. Their heights have the same residue modulo
7, so their widths after dividing by the exact power of seven in W are
both congruent to half of the similarly reduced W. This may be an
internal two-edge cut if there are two high components.

The C++ helpers `seven16.hpp` and `pre.hpp` apply these tests
to the candidate lists. They conservatively
skip a cut if the generated table would be too large. Compile
`c++ -O3 -std=c++17 verify16.cpp -o verify16`, then run `./verify16` to
compare the meet-in-the-middle implementation with direct subset tests on
35 deterministic small instances.

