# Five exceptional tiles at 16 pieces

Suppose a primitive board width is divisible by 11. The exponent gaps force `W` to contain 11 exactly once and `H` to be coprime to 11. Eleven tiles have width coprime to 11. The remaining five are called exceptional. Interchange the axes if 11 divides the height.

Write the five exceptional tiles in increasing order of normalized height residue $a_i=h_i/H\pmod{11}$ with ties broken by label. These residues are nonzero. All other heights are multiples of 11. Every generic vertical line meets a subset of exceptional tiles with residue sum one. Compress the sequence of these subsets into maximal consecutive slabs and write $m_s$ for the binary incidence vector of slab $s$.

* For each exceptional tile the ones are nonempty and consecutive. Its interval cannot span the width, so the first and last masks are disjoint.
* Two columns of the incidence matrix cannot coincide, since their tiles would have the same width.
* Each change between masks needs at least two exceptional endpoints because the two residue sums agree. With ten endpoints in total and at least one used at each board end, there are at most five slabs.

All exceptional endpoints have horizontal coordinate divisible by 11. To see this, consider all coordinates $x$ with a fixed nonzero residue $c$. Multiply the exact height balance at each coordinate by $(x-c)/11$ and add. Ordinary heights contribute zero modulo 11. Each exceptional tile with endpoints of residue $c$ contributes $A/11$ up to a common sign. This is a unit modulo 11, and there are fewer than eleven exceptional tiles, so none can have that residue.

For a slab of thickness $t_s$, both $t_s$ and $W$ are divisible by 11, with $W/11$ a unit. With $d_i=w_i/W=H/(16h_i)$, the exact equality

$$
(1,d_1,\ldots,d_5) = \sum_s (t_s/W) (1,m_s)
$$

can therefore be reduced modulo 11. In the field the vector on the left is $(1,(5a_1)^{-1},\ldots,(5a_5)^{-1})$. It must be in the row span of the augmented masks. Over the rationals the same equality implies that $(W,w_1,\ldots,w_5)$ annihilates every vector in the nullspace of the augmented masks.

Run `python rare_codegen.py` beside `rare_sequences.py`. The first pass enumerates all 2,002 sorted residue lists, tests the preceding mask conditions and retains 20 lists with a witness sequence. The second pass revisits every qualifying sequence for these lists, computes the nullspace by rational elimination and writes the 27 distinct systems to `rare5_data.hpp`. The C++ helper `rare_five.hpp` picks labels in residue order and uses the equations to look up forced widths by their unique value. It does not impose positivity of reconstructed slab lengths, so surviving subsets need not correspond to actual layouts.

The generic residue-list pass also works for $k=p+r$ when $p$ is prime, $p>r\ge2$ and $p$ divides $W$ exactly once. Replace 11 by $p$ and five by $r$ above. At $p=11$ the pass gives six lists for $r=4$ and 63 for $r=6$. Only the five-tile case is encoded in the C++ helper.
