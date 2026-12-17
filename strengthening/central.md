# Another cut when the tile count is twice a prime plus one

This note derives an optional strengthening. The large-prime histogram program only treats primes strictly above $k/2$ and does not apply this extra cut.

Assume a nonspanning equal-area square tiling of side $F$ with distinct widths, $k=2p+1$ tiles and $p$ prime dividing $F$ exactly once. This includes $k=23$, $p=11$, $F=23\cdot21!$. Write $U$ for the number of widths coprime to $p$ and $V$ for the analogous number of heights.

**Claim.** Each of $U,V$ is either zero or $p$. If both are $p$, the one tile $C$ with both sides divisible by $p$ is a corner tile, and

$$
\frac{w_C/p}{F/p}\equiv\frac{h_C/p}{F/p}\equiv 1\pmod p.
$$

**Proof.** Use the weighted seam balance with weight 1 on ordinary edges and $-k$ on the edge between the two boundaries. The residue-class count modulo $p$ first gives $U,V\in\{0,p,2p\}$. Since the tile area has valuation 2, the sets of coprime widths and heights are disjoint. If $U=2p$ then $V=0$ and the heights have valuations 2 on $2p$ tiles and 1 on the last tile. Divide the vertical coordinates by $p$ and identify residues modulo $p$. The two boundary vertices are in different classes. Exactly one ordinary and one marked edge cross between classes. The cut separating the class of one boundary vertex thus has size at most two, impossible in a nonspanning width-distinct tiling. Interchanging axes excludes $V=2p$.

Now let $U=V=p$. In the width graph exactly $p$ edges have width divisible by $p^2$. All belong to one connected block $H$. To see this, take a connected component of those edges and note that every coordinate in it has a common residue $c$ modulo $p^2$. Sum the balance equations within this component after multiplying each vertex equation by the coordinate minus $c$. Every crossing edge has valuation at most one, so its contribution vanishes modulo $p$. Each internal edge contributes one. The marked edge cannot be internal because its length is $F$. Thus each component with edges has at least $p$ edges, giving the assertion.

Contract just $H$, leaving every other vertex separate. Sum the equations over the contracted component, keep singleton equations elsewhere, and multiply each resulting equation by $p$. The terms of edges internal to $H$ cancel before reduction. Modulo $p$ the only surviving terms are the marked edge and $C$, both of valuation one. Neither is a loop. At each incident vertex there must be at least two surviving terms. These two edges must therefore be parallel after contraction. The original graph is simple by distinct widths and absence of a spanning tile, so the two edges already shared a boundary vertex outside $H$. At that vertex the surviving equation yields $p/w_C\equiv kp/F\pmod p$. Since $k\equiv1\pmod p$, this proves the width formula. The height proof is identical and shows the same tile meets a horizontal boundary, hence is in a corner.

If using one binary indicator per valuation class and one per nonzero normalized width residue for tiles of valuation one, impose $U=pz_x$, $V=pz_y$ with binary $z_x,z_y$. The count in residue $+1$ must be at least $z_x+z_y-1$.
