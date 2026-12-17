# Large-prime cuts from vertical and horizontal seam balances

These are necessary conditions for a width-distinct equal-area tiling without spanning tiles. The assumption holds when looking for the first feasible count. Arbitrary nonminimal tilings can have spanning tiles. Do not attach these cuts to an unrestricted model that allows them.

The method uses the seam balance from the [graph reduction](https://github.com/platers/mondrian-problem/blob/9d2c7c69972b861fa1f1e8fc67d01ccae348d052/perfect/layouts/Layouts.md). It works with residue classes of seam coordinates and uses no list of layouts or embeddings.

## Scope at 23 pieces

Let the board be an integer square of side $F$ and the tile area be $F^2/k$. Choose a prime $p$ with $k/2<p<k$ dividing $F$ exactly once. The cuts distinguish two cases.

- Every tile width and height is divisible by $p$ exactly once. The histogram restriction is inactive.
- On one axis exactly $p$ lengths are divisible by $p^2$. Call this the active axis. The remaining $k-p$ lengths on it are divisible by $p$ exactly once. The opposite axis has $p$ lengths coprime to $p$.

In the active case, divide each of the $k-p$ remaining lengths by $p$, normalize by the inverse of $F/p$ modulo $p$, and ignore sign. For example, residues $1$ and $p-1$ share the first bin. Keep the **counts** by bin. At $k=23$ the table sizes are small.

| Prime | Remaining lengths | All count vectors | After cuts |
| ---: | ---: | ---: | ---: |
| 13 | 10 | 3,003 | 302 |
| 17 | 6 | 1,716 | 8 |
| 19 | 4 | 495 | 3 |

The input count is the number of weak compositions of $k-p$ into $(p-1)/2$ bins. For $p=19$ the surviving multisets of unsigned residues are $(1,1,1,1)$, $(9,9,9,9)$ and $(1,6,7,7)$. These tables are relaxations. An allowed histogram need not occur in an actual tiling. In particular, their selectivity gives no exclusion of the case in which all three primes are inactive.

## Why the cuts are valid

**Seam balance.** Use the distinct horizontal coordinates of vertical tile sides as vertices. Each tile gives an edge between its left and right coordinates. This merges disconnected seams at a common coordinate, which preserves balance. Add the marked edge joining the two outer coordinates, of weight $-k$. Every ordinary edge has weight 1. For every vertex $i$ with coordinate $X_i$, including both boundaries,

$$
\sum_{j\sim i} \frac{\lambda_{ij}}{X_i-X_j}=0.
$$

This follows by dividing height balance by the common tile area. Distinct widths and absence of a spanning tile imply that even the augmented graph is simple. It is connected since each interior coordinate has both an incoming and an outgoing edge. Every nontrivial cut has size at least three. Sum the equations on one side of a cut. A lone crossing edge is impossible. Two ordinary crossing edges would have equal lengths. A marked and an ordinary crossing edge would force an ordinary length of $F/k$, giving a tile of full height. Transposition gives the same claims for the other axis because heights are distinct as well.

**Counting by residue class.** For any residue class $C$ of integer coordinates modulo $p$, choose an integer representative $c$. Multiply each vertex equation in $C$ by $X_i-c$ and sum. An edge internal to $C$ contributes its weight exactly. Every crossing term vanishes modulo $p$, since its numerator is divisible by $p$ and its denominator is invertible. Therefore the total weight of edges internal to each class is zero modulo $p$.

On the original grid $p$ divides $F$. The marked edge is internal to one class. The total weight of the entire graph is zero, hence the number of ordinary edges crossing between classes is a multiple of $p$. It is either zero or $p$ because $k<2p$. The product of each tile's dimensions has $p$-adic valuation two. Thus the two axes cannot both have $p$ coprime lengths, as these two sets would be disjoint. This proves the two cases above.

**Contracting the active axis.** Every length on the active axis is divisible by $p$. Connectivity lets us divide all its coordinates by $p$. The terminal span $F/p$ is now invertible modulo $p$. Normalize the residues to put the marked endpoints at 0 and 1. The preceding class argument on this divided grid puts all $p$ internal ordinary edges in a single residue class. No other class contains any internal edges. Call the exceptional class the hub.

Identify each residue class to a single vertex and remove the internal edges. The graph on the remaining classes has $k-p$ ordinary edges plus one marked edge. Every cut lifts to an original cut, so every degree is at least three and there are at most $\lfloor 2(k-p+1)/3\rfloor$ vertices. If a non-hub residue vertex has degree $d$, it represents at most $\lfloor d/3\rfloor$ original vertices. Consequently a pair of classes $i,j$ with more than $\lfloor d_i/3\rfloor\lfloor d_j/3\rfloor$ edges between them must contain the hub. The code requires that all such pairs have a common endpoint.

**Reciprocal balance on residues.** Sum the original vertex equations over each residue class, this time without multipliers. Internal terms cancel exactly in the rationals before taking residues. Every remaining denominator is invertible, so we get the same reciprocal balance modulo $p$ on the contracted graph. The generator tries each possible set of distinct residues containing 0 and 1. It quotients by the reflection $x\mapsto 1-x$, which preserves unsigned lengths. It fills the upper triangle of the edge multiplicity matrix one row at a time, maintaining the remaining incident balance at each residue. If $m$ ordinary edges remain, then adding $c$ edges in the current row leaves $2m-c$ degree contributions for all later vertices. Their combined unmet degree requirements cannot exceed that number. Each completed matrix is checked against the cut and hub conditions. Only the nonzero unsigned ordinary length histogram is retained.

## MILP implementation

The helper `add_cuts(k,F,B,pairs,var,row,exact)` uses the same variable and constraint callbacks as the digit model. The list `pairs` contains width and height digit-index arrays for each tile, least significant first. Store the arrays during tile construction and call the helper before assembling the matrix. The optional `primes` argument restricts the cuts to a subset of eligible primes. The helper assumes absence of spanning tiles. The table generator grows quickly beyond the counts reported here.

Each tile has one binary choice among two high cases and $p-1$ nonzero normalized width residues. For a low residue $r$, the normalized height residue is $1/(kr)$ in the finite field by equal area. In a high case the selected length is 0 modulo $p^2$, and the other length is left free modulo $p^2$. Its coprimality is implied by the existing product equation. The digit weights $B^j$ are reduced modulo $p^2$ before introducing an integer quotient and remainder. Each quotient is bounded by the number of digits times $B-1$.

At most one histogram switch is selected across both orientations. The number of high flags for an axis is exactly $p$ times its number of switches. In the height-active case the histogram is permuted by $r\mapsto |1/(kr)|$ to express it in width bins. Requiring each bin count to be at least the chosen coefficient gives equality when active because both totals are $k-p$. No table restrictions remain when inactive. In addition to these switches the digit model still enforces the exact product and non-overlap.

At $k=23$ the three tables jointly add 2,098 variables, 377 rows and 10,860 nonzeros to the base-32 model. Coefficients reach $19^2=361$. The sizes describe the formulation, with no solve-time claim.

## Tests

Run `python residue.py 23` to print the histogram counts. Run `python test_residue.py ../examples/solution.csv` with assertions enabled to exercise the linear encoding. It checks all 626 combinations of active orientation and table row at 23, an excluded synthetic histogram, and the 24-piece benchmark. Synthetic tests check modular constraints only and are not asserted to be tilings. All three eligible primes are inactive on the benchmark. The tests check the encoding of the generated tables and do not independently certify completeness of the table generator.
