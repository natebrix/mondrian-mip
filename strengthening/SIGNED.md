# Signed residue and boundary cuts

For a first width-distinct tiling with equal area, the no-spanning assumption permits the following cuts. They use neither the 24-piece layout nor any list of full tilings. Only the incidences of the exceptional tiles are enumerated. The cuts leave the case of all large primes inactive open.

## What changes at 23

On one axis, divide lengths by the board span. For an active prime $p$, exactly $p$ of these normalized lengths vanish modulo $p$ and the other $23-p$ are units. A histogram records the residues of the latter, with multiplicity. Here $r$ and $-r$ occupy different bins. Every active prime also forces at least one whole boundary line of unit tiles, with a prescribed multiset of normalized lengths perpendicular to that boundary.

| $p$ | Unit tiles | All signed histograms | Allowed by unsigned cuts | Signed cuts | Distinct shorter walls | Joint tables |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 13 | 10 | 352,716 | 42,231 | 3,109 | 72 | 3,993 |
| 17 | 6 | 54,264 | 181 | 21 | 7 | 22 |
| 19 | 4 | 5,985 | 22 | 4 | 3 | 4 |

The third column is $\binom{21}{23-p}$. For each old unsigned histogram $c$ in [residue.py](residue.py), $\prod_j(c_j+1)$ signed histograms project to it. Summing gives the fourth column. All signed survivors project to old unsigned survivors. For $p=13$ the count of distinct unsigned projections itself falls from 302 to 215. The joint table records both the histogram and each forced wall. These counts describe admissible residue data only. They give no lower bound by themselves and do not predict solver time.

For $p=19$ the entire joint table is short.

| Normalized lengths modulo 19 | One forced wall | Other forced wall |
| --- | --- | --- |
| 1, 1, 1, 1 | 1, 1, 1, 1 | unrestricted |
| 1, 7, 7, 13 | 1, 13 | unrestricted |
| 1, 7, 12, 13 | 1, 13 | unrestricted |
| 10, 10, 10, 10 | 10, 10 | 10, 10 |

## Proof of the projection

Use $k/2 < p \le k-2$ prime and grid $F=k(k-2)!$. The valuation of $F$ at $p$ is one. The argument in [residues.md](residues.md) gives three possibilities. Each normalized dimension on both axes is a unit, or one axis has exactly $p$ normalized lengths of valuation one while the remaining $m=k-p$ are units. In the active case call that axis $x$, transposing if necessary. All $x$ coordinates are $p$-integral.

Use a vertex for each distinct $x$ coordinate. Join the endpoints of each tile width by an edge of weight 1 and add a marked edge of weight $-k$ from the first boundary to the last. Write $x_i$ for the coordinate normalized by the board width. Height balance, including the marked edge, gives

$$
\sum_{j\sim i}\frac{\lambda_{ij}}{x_i-x_j}=0.
$$

The graph is simple, since widths are distinct and no tile spans the board. Every cut has at least three edges. A single nonzero current cannot balance. Two ordinary currents balancing would require equal widths. An ordinary current cancelling the marked one would require a spanning height.

**One connected component.** Retain the $p$ edges having positive width valuation. In any nonempty connected component their endpoint coordinates coincide modulo $p$. Multiply each vertex balance there by the coordinate minus a fixed component coordinate and sum. Each retained edge contributes 1. Every other term vanishes modulo $p$ since its denominator is a unit. The component size in edges is a positive multiple of $p$, so all $p$ retained edges form a single component $C$. It is induced and contains at most one terminal, since the terminals differ by 1.

**Small incidence matrix.** Contract $C$ to a center and keep all other vertices distinct, even if their residues coincide. The remaining $b=m+1$ edges include the mark. Every cut still has at least three edges, and parallel edges can occur only at the center. With $q$ vertices outside the center, $3q\le 2b-3$. Removing the center leaves a connected graph. Indeed, both surviving outside terminals, when present, are joined by the mark. For any outside component with no terminal, multiply its balances by the vertex coordinate minus a representative center coordinate, then reduce modulo $p$. Every edge internal to the component or joining it to the center contributes 1. Their number lies between 1 and $m<p$, impossible.

If $t$ edges lie entirely outside the center, these facts imply

$$
\max(q-1,3q-b) \le t \le \min\left(\binom q2,b-3\right).
$$

The lower degree bound follows from $b+t$ total outside incidences. At $k=23$, $q$ is at most 2, 3 and 6 for $p=19,17,13$ respectively. The generator enumerates simple outside adjacencies, multiplicities to the center, and a mark. It suppresses relabelings, checks every cut, and imposes no embedding test.

**Finite-field labels and real signs.** Sum the balances on $C$ before reducing modulo $p$. Internal terms cancel exactly. Assign the marked endpoints residues 0 and 1. Reversing this choice reflects the board and preserves all positive lengths. Each remaining bundle of $n$ edges has coefficient $n$ or $n-(k+1)$ if it contains the mark. Adjacent labels must differ. If one neighbor label $y$ is unknown and the other terms at $x$ sum to $S$, its equation is $S+c/(x-y)=0$. When $S,c$ are nonzero this determines $y=x+c/S$. The remaining free labels range over the full field.

Orient ordinary edges by increasing real coordinate. Outside terminals force the direction of their incident edges. Every other outside vertex has both an incoming and an outgoing edge. The directed subgraph outside the center is acyclic. Different original center vertices can have different real coordinates, so arcs to the center may have different directions even within a bundle. The generator tries all counts in both directions for each such bundle. If the source is outside, the smallest real coordinate in $C$ must have an incoming edge from an even smaller outside coordinate. Consequently the earliest outside vertex touching $C$ can only send into $C$. Dually, when the sink is outside, the last outside contact must only receive from $C$. The generator computes reachability on the outside vertices. A possible earliest contact has no predecessor among contacts, and a possible last contact has no successor among contacts.

An oriented edge $i\to j$ contributes the signed residue $x_j-x_i$. The incident edges of each outside terminal are exactly a boundary line of unit tiles. One or two lines are thereby forced, listed in order of cardinality with lexicographic tie breaking. A terminal in $C$ receives no wall restriction.

## MILP rows

The callback uses one binary class per tile among the two high cases and $p-1$ signed width residues. As in the unsigned model, digit weights reduced modulo $p^2$ and bounded integer quotients impose the congruences. A normalized unit width $r$ corresponds to height $1/(kr)$ modulo $p$. A high length vanishes modulo $p^2$ on the integer grid, with the opposite length free modulo $p^2$. The exact product ensures the opposite length is a unit on that grid.

For each axis $a$, a binary switch $u_a$ satisfies $\sum_a u_a\le1$ and the number of high tiles on that axis equals $pu_a$. Nonnegative continuous table weights $z_{a,j}$ sum to $u_a$ on that axis. For each bit of the row index $j$, require the sum of weights over rows having that bit set to equal a binary variable. If any axis is active, all positive weights must have the same bit in every position. This selects exactly one row with only $\lceil\log_2 N\rceil$ additional binary variables for $N$ rows. Signed width counts dominate their table counts and equality follows from equal totals in the active case. On the height-active axis, all three residue multisets are converted to width bins by $r\mapsto1/(kr)$.

The first forced wall chooses one of the two actual sides on the active axis. A nonempty second forced wall selects the opposite side. For each wall slot, a continuous tile-by-residue array is nonnegative and bounded above by the tile's binary residue indicators. When a side is selected, each tile's array sum equals its existing boundary incidence bit for that side. Column sums equal the selected wall histogram. Thus no high tile can enter a forced wall. The base digit model still enforces the exact sum of lengths along the actual side. For the fixed-board shape-selector model, replace digit congruences with the known residue classes of the candidate dimensions.

## Reproduction

With the three Python files next to the updated `strong.py`, run

```sh
python signed.py 23 --jsonl walls23.jsonl
python quotients.py 19 17 13 --output-prefix incidences-
python strong.py 23 --signed
python test_signed.py --compare --reference ../examples/solution.csv
```

The first command exports lines of the form `[k,p,all_unit_residues,first_wall,second_wall]`. The second exports the underlying oriented incidences and finite-field labels, including each outsider's exact signed height balance by its incoming and outgoing arcs. In Python, `strong.build(k, boundary_cuts=signed.add_cuts)` enables both sets of rows. The existing seven-argument callback `strong.build(k, cuts=signed.add_cuts)` enables just the signed histograms.

At base 32 the 23-piece model with these cuts has 95,089 rows, 57,934 columns and 432,511 nonzeros. The 24-piece reference satisfies the integrated model's 112,101 rows and variable bounds and decodes correctly. Its eligible primes are inactive. Separate synthetic active-prime assignments check the residue and wall encoding, and direct labeled brute force checks every table row and its completeness through six exceptional tiles on eight small instances. The $p=13$ table at 23 uses the proved enumeration with regression counts and an unsigned projection check. No independent brute force was run at ten exceptions.
