# Excluding every count below 24

**The run ended with zero unresolved boundary choices.** A smaller strict rectangular solution would give a solution of at least one of the finite integer programs below. Exact modular arithmetic excluded every program in the census. Together with the [integer-checked 24-tile construction](../examples/solution.csv), this gives a computer-assisted verification of the minimum over all rectangular boards.

This reproduces [the published lower bound](https://github.com/platers/mondrian-problem/blob/9d2c7c69972b861fa1f1e8fc67d01ccae348d052/perfect/search/Minimum.md). It uses the same graph reduction, plantri generator and core modular mathematics, with a separate implementation. The [coordinate MILP](../complete.py) at 23 remains unsolved. None of its timeouts, the constructive search bounds, or the 24-piece geometry enter this exclusion.

| Tiles | Graph records | Choices of boundary edge | Unresolved |
|---:|---:|---:|---:|
| 2–4 | Impossible by connectivity | 0 | 0 |
| 5–19 | 45,976 | 901,566 | 0 |
| 20 | 72,405 | 1,520,505 | 0 |
| 21 | 377,049 | 8,295,078 | 0 |
| 22 | 822,788 | 18,924,124 | 0 |
| 23 | 4,280,533 | 102,732,792 | 0 |
| **Total** | **5,598,751** | **132,374,065** | **0** |

These are actual input records. Symmetric edge choices and dual graphs can occur more than once. The reference scan used four OpenMP threads, GCC 14.2 with `-O3 -march=native -flto` and AVX512BW. It took about 401 seconds across all counts, including 354 seconds at 23, excluding graph generation. Runtime depends on processor and system load. The scalar version is available on machines without AVX512BW.

## Reproduce

Run from this directory using Linux, Python 3.10+, GCC with OpenMP and 128-bit integers, and [plantri 5.8](https://users.cecs.anu.edu.au/~bdm/plantri/). For the exclusion and controls Python needs only its standard library.

```sh
curl -fLO https://users.cecs.anu.edu.au/~bdm/plantri/plantri58.tar.gz
echo 'e78a944116fec9f2c9f5e484206276cc2b0043bae803e9815f4b2683614629b8  plantri58.tar.gz' | sha256sum -c -
tar -xzf plantri58.tar.gz
cc -O3 plantri58/plantri.c -o plantri
g++ -std=c++17 -O3 -march=native -flto -fopenmp scan.cpp -o scan
python3 replay.py --max-k 12 --threads 2
python3 replay.py --threads 4 --keep graphs
```

The first replay is a smoke test. The second runs through 23 and saves roughly 350 MB of ASCII graph lists. Omit `--keep graphs` for temporary files. Use `--graphs graphs` to rescan saved inputs. The script checks each input's line count and SHA-256 against [inputs.json](inputs.json), demands a successful exit with every record processed, and rejects any unresolved case. Compare [the reference output](results.txt) with the `SUMMARY` lines. Its fields are tile count, input offset, graphs read, graphs skipped by optional dual filtering, boundary choices tested and unresolved choices. The reference skipped none.

Success for the full range ends with

```text
PASS k=5..23 graphs=5598751 marks=132374065 unresolved=0
```

The separate positive control reads the known CSV. It checks two exact integer assignments to the network constraints and requires the corresponding marked edges to remain open under the sieve. A control could survive the sieve without tiling. For the separate geometric check, install the root requirements and run `python3 validate.py` in the repository root.

### Additional tests

```sh
python3 network.py info 23
python3 network.py check ../examples/solution.csv
python3 network.py solve 5 graphs/5.txt
python3 network.py check ../examples/solution.csv | sed 's/ marked bit .*//' > witness.txt
python3 crosscheck.py graphs --witness witness.txt
```

Only `network.py solve` uses SciPy/HiGHS. It builds and solves the small edge-choice MILP. The large-graph solver uses necessary arithmetic consequences of the same finite model. [The differential tests](modular.md#differential-tests) check direct enumeration through 11 and compare portable and optimized paths, including 5,000 cases sampled at 23. The direct tests accept early stopping on an inconclusive branch. They do not certify the entire implementation.

## Why these graphs cover all boards

**Normalize.** Divide horizontal coordinates by the width of the rectangle and vertical coordinates by its height. This yields a rational unit square with equal-area tiles and pairwise distinct widths, hence distinct heights. Rotated matches are allowed in this relaxation. Conversely, any such square can be cleared to an integer grid of side $N$ and stretched horizontally by $N+1$. Every width then exceeds every height. All shapes, including the board, are nonsquare, and rotations cannot create duplicates.

**Pass to a larger class.** Use connected maximal vertical seams as vertices, continuing straight through a crossing. Include the two boundaries $s,t$. Draw an ordinary edge across each tile and a marked edge from $s$ to $t$ outside the board. Contracting the seams produces a plane graph. The potential $x_i$ of each seam is its normalized position. Ordinary differences have distinct nonzero magnitudes. At each interior seam, adjacent heights on the two sides sum to the same value. Each height is $1/(k|x_i-x_j|)$.

Consider all planar networks with a connected ordinary graph, $k\ge2$ ordinary edges, a marked edge joining $s,t$, rational potentials $x_s=0,x_t=1$, distinct nonzero absolute ordinary differences and the corresponding interior balance equations. A tiling supplies such a network. We need only this direction. If a counterexample exists through 23, take a **minimum network in this larger class**. This permits reductions that need not produce actual tilings.

For the ordinary edges, the net reciprocal sum at $t$ is $k$. Multiply each vertex sum by its potential and add. Every edge contributes one, and every interior sum vanishes. The sum at $s$ is its negative. The full equation is therefore

$$
\sum_{j\sim i}\frac{\lambda_{ij}}{x_i-x_j}=0
\quad\text{for every }i,\qquad
\lambda_{ij}=\begin{cases}1&\text{ordinary},\\-k&\text{marked}.\end{cases}
$$

**Minimality forces a simple 3-connected graph.**

1. Orient ordinary edges by increasing potential. Each interior vertex has both lower and higher neighbors. Thus each edge is on a strictly increasing $s$–$t$ path and interior potentials are strictly between zero and one.
2. Two ordinary edges in parallel repeat a difference. A direct ordinary $s$–$t$ edge could be removed while retaining connectedness and all interior balances. A sole remaining edge would repeat that difference. Thus even with the mark the graph is simple.
3. If a single vertex separated a component from all surviving terminals, an increasing path through the component would have to visit the separator twice. The mark keeps surviving terminals together. No such cut exists. An interior vertex of degree two forces equal lengths. This also rules out graphs on at most three vertices.
4. For a two-vertex separator $a,b$, take a component with no surviving terminal. Its increasing paths enter and exit through different separator vertices. Keep that component and its links to $a,b$ and add a new mark from $a$ to $b$, drawable along a discarded path. Such a path exists because there is no one-vertex cut. Rescale affinely between $a$ and $b$. This is a smaller network with at least two ordinary edges, contradicting minimality.

At least four vertices of degree at least three require at least six edges, so $k\ge5$.

**Use the dual.** The signed currents $\lambda_{ij}/(x_i-x_j)$ form a circulation. On the faces they define potential differences after division by $k$. A closed dual path has zero net change because the current across any cut is zero. The marked dual difference has magnitude one, and the ordinary differences have distinct magnitudes $1/(k|x_i-x_j|)$. Reciprocal balance follows by telescoping primal differences around each face not incident to the marked edge. Deleting the dual mark leaves a connected graph because the primal mark is not a loop. This gives another minimum network. In particular both directions have differences strictly below one, so every ordinary difference is strictly above $1/k$ too.

With $m=k+1$ edges, Euler gives $n+n^*=m+2$. Take the smaller of the primal and dual vertex counts. Simplicity and planarity give $m\le3n-6$. Thus it suffices to run `plantri -pa -e<m> <n>`, with the numbers substituted, for every

$$
\left\lceil\frac{m+6}{3}\right\rceil \le n \le
\left\lfloor\frac{m+2}{2}\right\rfloor .
$$

We try every possible mark. Reflection interchanges its ends. This range may be empty, as at six tiles.

## Bounding the integer grid directly on the network

Here is a valuation argument for the [shorter factorial bound](https://github.com/platers/mondrian-problem/blob/9d2c7c69972b861fa1f1e8fc67d01ccae348d052/perfect/Reductions.md). It avoids assuming that the reduced network can be drawn as a tiling.

Fix a prime $p$. List the distinct negative valuations $v_p(x_i-x_j)$ on ordinary edges in ascending order, then append zero. For consecutive entries $r<s$, group vertices by the equivalence $v_p(x_i-x_j)\ge s$, with $v_p(0)=+\infty$. In each class subtract a representative potential $c$ and multiply the equation at vertex $i$ by $x_i-c$. Sum over all vertices.

Each edge internal to a class contributes exactly its weight. Every crossing term has valuation at least $s-r$, since the denominator has valuation at most $r$. The mark is internal because its valuation is zero. If $b$ ordinary edges cross, the internal weights sum to $(k-b)-k=-b$. Consequently $p^{s-r}$ divides $b$.

The successive $b$ are strictly increasing positive integers at most $k$. Summing the gaps bounds the largest denominator exponent by $v_p(k!)$. If $p\mid k$, this already equals $v_p(k(k-2)!)$. Otherwise the ordinary reciprocal sums at both terminals are units modulo $p$. Each terminal has some incident ordinary difference with valuation at least zero, or every reciprocal at that terminal would be divisible by $p$. The two edges are distinct by absence of a direct ordinary terminal edge. Thus $b\le k-2$ throughout, giving the same shorter bound.

Apply the result on the dual as well. With $F=k(k-2)!$, all scaled differences and hence all potentials $X_i=Fx_i$ are integers. The complementary lengths are also integers. The ordinary lengths come from

$$
A=F^2/k,\qquad D=\{d>0 : d\mid A,\quad F/k<d<F\}.
$$

## An integer program on each graph

Orient every edge $e=(u,v)$ by its vertex indices. Choose exactly one binary column per edge from

$$
(\Delta_e,h_e)=(F,-F)\quad\text{or}\quad
(\Delta_e,h_e)=\pm(d,A/d),\qquad d\in D .
$$

Each of $\Delta_e$ and $h_e$ is a linear expression in the edge's binary variables, weighted by the corresponding column coefficients. Choose exactly one marked column over the graph. For each $d$ use at most one ordinary column of either sign over all edges. Introduce integer potentials $0\le X_i\le F$ with $X_v-X_u=\Delta_e$. Require zero net signed $h$ at each vertex. All constraints are linear. A global reflection lets the marked column have positive difference. The graph argument proves the required implication from a hypothetical smaller tiling to a feasible integer program somewhere in the census.

At 23 the domain contains 713,702 lengths, excluding the two spanning endpoints of the published inclusive table. That would mean **34,257,720 binary variables per graph**, before the potential variables. [network.py](network.py) materializes this formulation only for small cases.

The scalable computation eliminates column choices implicitly. For each admissible prime it branches over vertex residues, propagates the balance equations, uniquely lifts nonsingular assignments, and tests the possible signed length residues against the divisor domain. Singular or otherwise unresolved branches cause a retry of the **entire marked edge** at another prime. Any surviving mark after the final prime is reported as `OPEN` and prevents a successful exclusion. See [the arithmetic and implementation details](modular.md).

## What the computation establishes

A minimum network through 23 would have survived at least one mark. There were none. The search requires no predicted frame, board aspect ratio, denominator cap from the benchmark or maximum seam degree. It establishes the minimum count in combination with the feasible 24-piece example. It does not enumerate all 24-piece layouts or establish uniqueness or minimum board area.

This is a reproducible computer-assisted argument. It relies on the mathematical reduction, plantri's coverage, correct code and execution. The input hashes and summaries audit coverage and identify the run. A full verification reruns the search. There is no standalone MILP infeasibility certificate or formal proof for the full range here. [The separate line models](../lines/) have narrower coverage and additional proof files.

### Attribution

- [Graph reduction and duality](https://github.com/platers/mondrian-problem/blob/9d2c7c69972b861fa1f1e8fc67d01ccae348d052/perfect/layouts/Layouts.md)
- [Divisor sieve, lifting and 23-piece graph census](https://github.com/platers/mondrian-problem/blob/9d2c7c69972b861fa1f1e8fc67d01ccae348d052/perfect/search/twentythree.md)
- [Published minimum and scope](https://github.com/platers/mondrian-problem/blob/9d2c7c69972b861fa1f1e8fc67d01ccae348d052/perfect/search/Minimum.md)
- [Freeman Slaughter's strict rectangle and replication](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle)
