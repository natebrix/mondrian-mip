# Signed cuts from a small prime

Write `W,H,A,k` for the two primitive board lengths, common tile area and tile count. The assumptions here are integral dimensions, equal areas, distinct widths and no spanning tiles. Work with a prime `p` dividing `W`. Suppose exactly `p` tiles have widths coprime to `p`. Call this set `B`. Interchanging the axes gives the corresponding height test.

For some integer `b` between 1 and `(p-1)/2`, each member of `B` has width congruent to `+bi` or `-bi` for a unique `i` in that same range. Let `c_i` count members of class `i`, and let `S_i` sum their heights with the indicated signs. Replacing `b` by its negative just negates all the sums. The following table gives necessary alternatives.

| Prime | Counts | Exact constraints |
| --- | --- | --- |
| 3 | 3 | S1 = 0 |
| 5 | 5, 0 | S1 = 0 |
| 5 | 4, 1 | S1 + 2 S2 = 0 |
| 7 | 7, 0, 0 | S1 = 0 |
| 7 | 6, 1, 0 | S1 + 2 S2 = 0 |
| 7 | 4, 1, 2 | S1 = S2 = −S3 |
| 7 | 6, 0, 1 | S1 + 3 S3 = 0 |
| 7 | 4, 3, 0 | S1 + 2 S2 = 0 |

The last two alternatives disappear when all endpoints of tiles outside `B` have horizontal coordinate divisible by 7. This condition holds at 15 pieces whenever 7 divides the width. The proof is below. The same identities hold with each signed sum replaced by the signed count on **any one horizontal line** through tile interiors, with the same choice of `b` throughout.

## Proof by residue counts

At every interior horizontal coordinate, the sum of the heights of tiles ending there equals the sum of heights of tiles starting there. At the two ends of the board the differences are opposite and both have magnitude `H`. Sum these relations within each residue modulo `p`. The board ends cancel and so do tiles outside `B`. Thus the endpoint balance is exact at every residue.

Let `n_ij` count tiles of `B` with unordered endpoint residues `i,j`, for `i<j`. Extend by symmetry. Across any subset of residues the number of crossing tiles is zero or at least three. One would violate balance and two would have equal heights. In particular, at most `floor(2p/3)` residues occur. Divide the endpoint balance by `A` so that each term is a signed reciprocal width. Reduction modulo `p` is legal for every tile of `B`. The resulting equation at residue `i` is

$$
\sum_{j\ne i}\frac{n_{ij}}{j-i}=0\pmod p.
$$

One can translate and rescale all residues to put an occupied pair at 0 and 1. For at most four residues and total count at most seven, enumerate the nonnegative multiplicities summing to `p` and check the preceding constraints. Run `python residue_cuts.py` for a short exact audit using the Python standard library. The audit enumerates endpoint residue counts only.

To check an identity with coefficients `d_i`, assign an integer potential to the normalized residues. Across every occupied ordered pair whose difference is `+i`, the potential must increase by `d_i`, and for `-i` it decreases by `d_i`. The script verifies these differences exactly for every retained table. Summing the changes weighted by tile heights gives zero by balance. A generic horizontal line runs from residue zero to itself in the original coordinates, so the same changes also sum to zero along that line.

For the additional restriction, suppose all endpoints outside `B` lie in one distinguished residue together with the board ends. After normalization this residue may have any name. For every other residue, each actual coordinate contributing to it is internal and touches at least three tiles by exact balance and distinct heights. If `D_i` is the total endpoint count at residue `i`, then there are at most `floor(D_i/3)` such coordinates. Two distinct tiles cannot have the same actual endpoint pair since their widths would agree. Consequently for every pair avoiding the distinguished residue,

$$
n_{ij}\le \lfloor D_i/3\rfloor\lfloor D_j/3\rfloor.
$$

The audit tries each possible distinguished residue. Each of the last two alternatives violates this bound.

## Why the stronger test works at 15

For `k=15` and `p=7`, the exponent gap bounds imply that if 7 divides `W`, it divides it exactly once. The only possibilities for width exponents are seven zeros and eight ones if 7 does not divide `H`, or seven zeros, one one and seven twos if 7 divides `H`. Write `a` for the exponent of 7 in `A`.

Consider tiles whose heights are coprime to 7. Join their two horizontal endpoint coordinates for each tile. Within each connected component all these coordinates share one residue modulo `7^a`. Any component missing both board ends contains a multiple of seven tiles. Indeed, choose a coordinate `c` of the component, multiply each local height balance at coordinate `x` by `(x-c)/7^a` and add. All other tiles have heights divisible by 7, while each tile in the component contributes `A/7^a` up to a common sign. The same argument works even when the component touches a board end if 7 divides `H`.

If 7 does not divide `H`, both ends must be incident to a height coprime to 7. At least two of the eight such tiles are needed because none spans the width. The remaining six cannot form a separate component. Thus every endpoint outside `B` is divisible by 7.

If 7 divides `H`, all seven tiles with heights coprime to 7 form one component with endpoint coordinates in a single residue modulo 49. They cannot touch both board ends. At a missing end the unique tile with width exponent one must be present, since the other available tiles have heights divisible by 49 while `H` does not. This tile cannot touch both ends. Hence the component touches the opposite end, and again every endpoint outside `B` is divisible by 7. Interchanging axes forces the unique middle tile to occupy a corner. Its width is congruent to `W` modulo 49 and its height to `H` modulo 49 by summing the two adjoining boundary lines.

## Other small-prime checks

For an even board width, the odd widths are exactly the tiles crossing from one horizontal coordinate parity to the other. Exact height balance across that cut partitions their heights into two groups of equal sum. Their number is even by the exponent gap bound and at least four by distinct heights.

If 3 divides the width and six widths are coprime to 3, sign each of their heights by whether the width has residue +1 or −1 modulo 3. Let S be the resulting sum. Either S is zero or these six signed heights split into three pairs each summing to S/3. Indeed, orient the residue pairs cyclically from 0 to 1, 1 to 2, and 2 to 0. Exact endpoint balance gives the same signed total on each pair. The reciprocal test gives equal multiplicities modulo 3. With a missing pair all totals vanish. With all three pairs occupied, counts summing to six are either 2,2,2 or 4,1,1. The latter forces two singleton heights to agree.

For any prime p dividing the width, let B be all tiles of width coprime to p. For any other prime q the largest q-exponent of the widths in B must be attained at least twice. Otherwise the corresponding height has strictly smaller q-exponent than every other height in B and cannot cancel in the exact balance at either endpoint residue modulo p. In the three-tile case with q equal to 2, exactly two widths attain that maximum since an odd number of odd integers cannot sum to zero with signs.
