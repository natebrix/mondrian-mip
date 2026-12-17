# Checking a fixed seam graph with modular arithmetic

These notes explain `modular.hpp`. They assume the [graph reduction and grid argument](README.md#why-these-graphs-cover-all-boards) based on the work of [platers and contributors](https://github.com/platers/mondrian-problem/tree/9d2c7c69972b861fa1f1e8fc67d01ccae348d052/perfect). The finite-field and lifting strategy also follows that work. The implementation here uses a shared assignment order, simultaneous masks of marked edges, branch propagation, and a signed residue table. It is an independent implementation of related mathematics.

## Scope of a fixed graph decision

For a minimum candidate count $k$ take $F=k(k-2)!$ and $A=F^2/k$. The graph has $k+1$ edges with one marked boundary edge $ab$. An ordinary edge has signed length $d$ between its endpoint potentials. Its complementary length is $A/d$, with sign. The marked edge carries a signed length and complementary length of opposite signs. Reflection lets us choose $(F,-F)$.

In the finite binary model one selects one pair of lengths per edge, requires consistency around potential cycles and conservation of complementary lengths at vertices, and uses each ordinary absolute length at most once. The eligible ordinary absolute lengths form

$$
D=\{d>0: d\mid A,\ F/k<d<F\}.
$$

Both inequalities are strict because a spanning tile on either axis is ruled out in a minimum example. This omits the two endpoints compared with a divisor table using closed bounds. The code builds this set from the exponents $2v_p(F)-v_p(k)$ and never constructs $F^2$ as a machine integer.

Normalize potential coordinates by $F$, orient the marked edge to fix $x_a=0,x_b=1$, and assign weights $\lambda_e=1$ for ordinary edges and $\lambda_{ab}=-k$. Dividing complementary-length conservation by $F/k$ gives, at **every** vertex $i$,

$$
\sum_{j\sim i}\frac{\lambda_{ij}}{x_i-x_j}=0.
$$

The modular procedure uses necessary consequences of the finite binary model. An excluded edge means that no assignment on this graph with that boundary choice can satisfy all its constraints. An open edge is inconclusive, even if its modular labels are unique. No floating-point MILP status contributes to an exclusion.

## Exact filtering over a prime field

Use only primes $p$ coprime to $F$. The value $k$ divides $F$, and every $d$ divides $A$, so all relevant denominators are units modulo $p$. Adjacent vertices must have distinct residues, including the marked endpoints. Vertices not joined by an edge may coincide modulo $p$.

Every affine map $x\mapsto ux+v$ with $u\ne0$ preserves this system. The implementation chooses **any one adjacent pair** as the initial labels 0 and 1. This allows different choices of marked edge to share the same search. Every feasible assignment has a representative in this normalization. Before lifting, the program renormalizes at the actual marked endpoints. The `plan` function estimates branching cost with floating-point arithmetic. This only chooses the next vertex and the initial adjacent pair. No label is eliminated by this estimate.

The scalar steps maintain a mask of candidate marked edges.

- If no assigned vertex has a single unknown neighbor, try each residue at the next vertex. Reject values equal to assigned neighbors.
- Otherwise a vertex $i$ determines its last unassigned neighbor $j$. If $S$ is the sum of known terms, $S=0$ makes the equation impossible since the last term is nonzero. For $S\ne0$, the only choice is $x_j=x_i+\lambda_{ij}/S$. The routine handles the ordinary prescription and splits off the possible marks incident at $i$ whenever they change the equation.
- When all neighbors of $i$ are known, let $T$ be its sum computed with all weights 1. A mark away from $i$ requires $T=0$. A mark $i\ell$ requires $T=(k+1)/(x_i-x_\ell)$. These tests also cover $p\mid(k+1)$, where all marks are equivalent at this first digit.

On a CPU with AVX512BW support, the last freely chosen label for primes up to 31 is expanded in 32 lanes. A lane is one candidate value in $[0,p-1]$. Higher lane indices are masked off. Each subsequent assignment is forced. The same pivot and closure equations are applied, keeping separate lane masks where the mark can change their values. The vector implementation may split coincident branches when $p\mid(k+1)$, which gives the same surviving marks. All lifting is scalar.

## Lifting and signed residue buckets

For one residue assignment, fix the marked ends and form the negative Jacobian $J$ on the other vertices. This is a weighted Laplacian with edge weights $1/(x_i-x_j)^2$ and the two boundary rows and columns removed. The marked edge does not occur in an interior equation. If the matrix is singular modulo $p$, leave this marked edge open for another prime. The program never excludes a branch merely for singularity.

For a current solution $y$ modulo $q=p^j$, compute its interior residuals $R$ modulo $pq$. The only candidate digits for an extension are

$$
J\delta=R/q\pmod p,\qquad y'=y+q\delta.
$$

This follows by first-order expansion, since $q^2$ is a multiple of $pq$. Nonsingularity gives a unique digit. For a current nonzero edge difference $d$ and inverse $z$ modulo $q$, use

$$
z'=z+q\left(\frac{1-dz}{q}z\bmod p\right).
$$

A previous update to $y$ may have changed $d$ by a multiple of $q/p$. In that case the code first repairs the inverse from $q/p$ to $q$, then from $q$ to $pq$.

For the final prime power $Q$, store one bucket for each signed residue pair represented by $r=\min(d\bmod Q,(-d)\bmod Q)$ for $d\in D$. Each key carries a bit indicating whether two or more distinct lengths landed in that bucket. Linear probing compares the entire key, so hash collisions never erase candidates. For every ordinary edge the corresponding bucket at $F(y_i-y_j)$ must be populated. If two ordinary edges are forced into the same singleton bucket, they have equal absolute length, which is forbidden. Missing buckets and repeated singleton buckets are the only rejection rules after nonsingular lifting.

A boundary choice survives a prime if at least one residue branch is singular or passes the bucket checks. The next prime retries that boundary choice from scratch. Only an empty surviving mask counts as exclusion of every mark on the graph.

## Numeric limits and trust boundary

For $4\le k\le24$, $F<2^{75}$ and products in the divisor-generation loop are less than $67F$. That loop uses unsigned 128-bit integers. The matrix has at most 12 interior variables, with the largest tested prime 67. The final prime power is below $2^{31}$, so multiplying two residues fits a signed 64-bit integer. In the inverse update only the reduced value of the old inverse modulo $p$ multiplies the divided residual. Accumulated vertex residuals are bounded by $13Q$. There are at most 25 edge marks in a 32-bit mask.

The exclusion is computer-assisted. Correctness depends on the graph reduction and denominator theorem, complete input generation, this program and its execution. The independent checks below exercise these assumptions locally. They are not a formal verification of the code.

## Differential tests

Compile with GCC or Clang and C++17. To compare implementations, use Python 3.10+ with `crosscheck.py`, `probe.cpp`, and `modular.hpp` in the same directory. The input folder contains one ASCII graph list per tile count, named `5.txt`, `6.txt` and so on.

```sh
python crosscheck.py path/to/graphs --small
python crosscheck.py path/to/graphs --witness path/to/witness.txt
```

The small mode uses complete Cartesian enumeration of all first-prime assignments through 11 tiles and compares the per-mark counts when no branch stopped early. If an open branch stopped early, the count must be positive and cannot exceed the full count. It also compares pooled and separate marked-edge decisions. Full mode additionally compares the portable and AVX512BW backends when available, checking the surviving mask and counts of visited and singular roots for each graph. The larger comparison uses all 11,309 graphs through 18, 3,000 deterministic samples at 23 for the first prime, and 2,000 consecutive 23-tile graphs for the full prime list. A supplied 24-tile witness file must contain only genuine feasible graph examples.
