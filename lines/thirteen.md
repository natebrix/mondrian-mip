# Extension to 13 pieces

This run assumes the separate 2–12 exclusion. It yields **at least 14 pieces** on any rational rectangular board under the same distinct-width requirement. It does not cover 14–23.

```sh
g++ -O3 -std=c++17 line_bound.cpp -o line_bound
./line_bound
./line_bound --thirteen
./line_bound --thirteen --models | python line_mip.py --thirteen
python board_audit.py --thirteen
```

The same prime multiplicity recursion from [the 2–12 argument](README.md) gives 33,048 primitive board candidates up to transposition. The additional test below and the prime-count filtering leave 2,193 boards, with at most 69 individual width candidates each. The two line families reduce this to 1,347 boards, then cross-support filtering leaves 146. The exact integer search rejects all 146. The [sparse MILP](README.md#sparse-milp-using-line-thickness) and [Boolean certificates](../certificate/residual.md) independently reject the same 146 residual boards. These checks share the preprocessing. The audit separately recomputes the initial board count from the valuation bounds.

## An extra restriction modulo 11

Each primitive dimension divides 13!, so the exponent of 11 in each side is at most one. Suppose 11 divides the width W. Some tile has width coprime to 11 by primitivity. The gap condition from the earlier proof forces exactly 11 such tiles. In detail, the tile area has exponent at least one. The first gap starts at zero, so the number of tiles at zero is a positive multiple of 11 less than 13. Similarly, if 11 divides H there are 11 tiles whose heights are coprime to 11. Both situations cannot hold together since the two sets would be disjoint. The code handles the other orientation by transposition.

Therefore H is a unit modulo 11. Eleven tiles have height divisible by 11, and the other two have width divisible by 11. Every generic vertical line meets at least one of the latter two tiles, since its total height is H. Neither of these two spans W, so each has a line meeting it and missing the other. Thus each has height congruent to H modulo 11. A vertical line meeting both would give H congruent to 2H, impossible. Their horizontal projections have disjoint interiors and cover W.

The code thus discards a candidate exceptional tile unless its height is congruent to H and the complementary width W minus its width is an admissible tile width. Before constructing the bit masks the code filters multiplicity profiles using the remaining candidate counts. All later tests are the same ones as for 2–12.

At 13, W and H each divide 13!. The program checks for signed 64-bit product overflow before computing the board area. If the bit set, power array or product capacity were insufficient it would stop. The reported run completed without overflow.
