# Integer cuts from line thickness and boundary transitions

These tests use the candidate line sets of the board enumeration. They require distinct tile widths, a common positive area and no spanning tile. No particular board shape or known layout enters the tests. Each step uses integer arithmetic. For a minimum-size argument, the no-spanning condition follows by taking a smaller nonempty rectangle on either side of a spanning tile.

## Conditional line widths

Fix a proposed horizontal row $P$. Every generic vertical line meets $P$ in exactly one tile. Partition the possible vertical patterns into classes $C_i$ according to the shared tile $i$ in $P$. If $P$ occurs, the total width of the lines in class $C_i$ is exactly $w_i$. Thus each class must have at least one pattern. A generic line avoids the finitely many cuts parallel to it.

In the weighted MILP let $t_c$ be the combined thickness of all strips having vertical pattern $c$, and $x_j$ indicate use of tile $j$. Conditioning on $P$ gives

$$
\sum_{c\in C_i} t_c=w_i,\qquad
\sum_{c\ni j} t_c=w_j x_j,\qquad t_c\ge 0.
$$

For each tile $j$ this implies the bounds

$$
\sum_{i\in P:\ \forall c\in C_i,\ j\in c} w_i
\leq w_j x_j \leq
\sum_{i\in P:\ \exists c\in C_i,\ j\in c} w_i.
$$

The lower sum counts classes forced to contain $j$. If it is positive, $j$ must occur. The upper sum counts all classes where $j$ could occur. If $w_j$ lies outside the interval, the tile cannot occur. A conflict with a required tile rejects $P$.

In [the shared projection code](../common/projection.hpp), `consistent` starts a local pool with all available tiles, marks the pivot line mandatory and iterates these bounds together with the prime-exponent profile checks. A candidate class may contain extra patterns. They can only weaken the bounds. The local pool shrinks and the mandatory set grows, so iteration terminates. On a genuine tiling the actual lines and labels remain feasible throughout. After rejecting unsupported rows, the same reasoning applies to columns with heights in place of widths. The function `weighted` alternates the two directions.

## The first change from either edge

Take a row $P$ immediately inside the top edge. All its tiles start at height zero. Its widest tile $i$ has the unique shortest height $h_i$. Immediately below that height, the next row $R$ contains exactly $P$ minus $i$ together with new tiles whose widths sum to $w_i$. There must be at least two new tiles, since one would duplicate the width of $i$. This gives a finite list of candidates $(P,R)$.

For each candidate, all vertical lines must cross both rows exactly once. Use $R$ as the pivot and repeat the width bounds with both rows mandatory. As an extra check, the labels on each transverse line together with the current required labels must satisfy the profile tests.

A bottom-edge candidate $(Q,S)$ is treated symmetrically. The outer rows $P$ and $Q$ are disjoint because no tile spans the board. Every label in $P\cup R$ has known distance from the top edge, either zero if in $P$ or $h_i$ otherwise. The analogous distance from the bottom is known for every label in $Q\cup S$. For each shared label the two distances plus its height must equal the board height. The code checks this equality and repeats the class bounds with all four rows required, using the intersection of the two local pools.

At least one compatible opposite pair must survive. The same condition applies on the other axis. The test checks each unordered candidate pair once. Even when applying the bounds using just one of the two interior rows as the pivot, every genuine tiling satisfies those bounds. The pair test does not assume a guillotine cut or any order for the remaining lines.

## Scope

The function `projections` combines the weighted and opposite-pair tests. A rejection proves infeasibility for the supplied candidate sets. A survivor would need further checks. Exhaustiveness of the initial board and line sets depends on the preceding enumeration. This is a reproducible computer-assisted argument with no floating-point infeasibility verdict and no stored search tree.
