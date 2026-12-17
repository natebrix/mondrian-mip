# An all-board lower bound from line patterns

The line programs exclude **2 through 18 pieces** over all rational rectangular boards with equal-area tiles and distinct widths. That gives a lower bound of 19 without enumerating all planar seam graphs. No board size, layout or denominator cutoff comes from the known 24-piece solution. The [separate graph calculation](../proof/) covers the full range through 23.

| Tiles | Primitive boards | Residual boards | Exact exclusion | Numerical check |
|---|---:|---:|---|---|
| 2–11 | [Counts](line-run.txt) | 0 | Preprocessing | — |
| 12 | 6,648 | 19 | Line cover and [Boolean proofs](../certificate/residual.md) | 19 infeasible |
| [13](thirteen.md) | 33,048 | 146 | Line cover and Boolean proofs | 146 infeasible |
| [14](14/) | 43,614 | 21 | Line cover and boundary pairs | [21 infeasible](14/mip14-run.txt) |
| [15](15/) | 210,608 | 55 | Boundary pairs | [55 infeasible](boundary/off15.txt) |
| [16](16/) | 523,830 | 6 | Boundary pairs and line cover | [5 infeasible, 1 eliminated by its empty axis](boundary/off16.txt) |
| [17](17/) | 1,035,180 | 31 | Boundary pairs and line cover | [29 infeasible, 2 eliminated by empty axes](boundary/off17.txt) |
| [18](18/) | 1,066,008 | 0 | [Ordered strips and exact network reachability](18/flow.md) | 103 small test instances |

The residual columns count boards after progressively stronger filters, so they need not increase with the tile count. Each count assumes the exclusions below it. The model gives necessary conditions for a tiling. Integer enumeration and exact implications of the equations establish infeasibility. The numerical solves are comparisons. All checks share the initial board and line generators. The [boundary replay](boundary/) documents a solver presolve issue discovered using a feasible 24-piece control.

## Reproduce

Run from this directory with Bash, GCC and Python 3.10 or later. The programs use GCC's unsigned 128-bit integer extension. Only the MILP comparison requires SciPy. First replay the base cases through 13.

```sh
set -o pipefail
g++ -O3 -std=c++17 line_bound.cpp -o line_bound
./line_bound
./line_bound --thirteen
python board_audit.py
python board_audit.py --thirteen

./line_bound --models | python line_mip.py
./line_bound --thirteen --models | python line_mip.py --thirteen

./line_bound --models | python -S ../certificate/residual_certificate.py ../certificate/residual.json
./line_bound --thirteen --models | python -S ../certificate/residual13.py ../certificate/thirteen.json.gz
```

An unresolved board makes the integer search exit with an error. `--models` also emits the filtered instances before the final integer search, one JSON line per board. `board_audit.py` uses bottom-up reachability for each prime and counts transposition orbits to check the initial totals. [Proof replay](../certificate/residual.md) uses the Python standard library.

For the extension through 18 use the [replay driver](replay.py), which verifies stream counts and digests and runs the second integer checker. Add `--mip` for compact numerical comparisons. The additional [full sparse MILP at 14](14/) is a separate optional run.

```sh
python replay.py --jobs 3
python board_audit.py --all
python test_corner.py
```

Use `--k 14`, `--k 15`, `--k 16`, `--k 17` or `--k 18` to replay one count, conditional on the smaller counts. At 16 and above, the optional `--jobs` setting runs up to three shards concurrently. At 18 every branch fails before the residual boundary model. The [flow model](18/flow.md) is checked by exact traversal. The separate time-indexed MILP applies to the small regression tests only.

The board audit recomputes the initial candidate counts through 23. The last command tests [additional residue incidence cuts](corner.md) that can be used to separate invalid label sets. These experimental cuts are independent of the recorded exclusions.

At 12, 3,370 of the 6,648 primitive boards have enough widths, 753 pass the prime-count test, 413 support initial line families and 19 survive line compatibility filtering. At 13 the corresponding [run](line13-run.txt) also applies the [prime 11 test](thirteen.md). See the sparse solver transcripts at [12](mip12-sparse.txt) and [13](mip13-sparse.txt).

## Why the search is finite

This argument builds on the sampling technique in [platers' denominator reductions](https://github.com/platers/mondrian-problem/blob/9d2c7c69972b861fa1f1e8fc67d01ccae348d052/perfect/Reductions.md). The program retains entire multiplicity vectors of prime exponents as constraints on the tiles.

Consider a smallest counterexample with at least two equal-area tiles of distinct widths. All heights are distinct too. No tile can span a side of the board. If a tile spans the width, removal leaves at most two rectangular pieces. Any nonempty piece must contain at least two tiles, since a single tile would repeat the spanning width. The same argument works vertically. A smaller example would contradict minimality.

Clear denominators. Divide horizontal coordinates by the gcd of all widths and vertical coordinates by the gcd of all heights. Each coordinate of a tile corner is a sum of tile dimensions from a generic transverse line, so this operation preserves integrality. Write the primitive board as $W\times H$, the common area as $A$, and the count as $k$, so $WH=kA$. The reduction preserves distinct widths. Allowing squares and rotated matches in this weaker search is safe because every strict solution has distinct widths.

Fix a prime $p$. Write $x=v_p(W), y=v_p(H), a=v_p(A)=x+y-v_p(k)$. The width exponents range from zero to $a$ since both axis gcds are one. For successive *occupied* width exponents $t<z$, let $j$ count the tiles with exponent at most $t$. Then

$$
\min(z,x)-t\le v_p(j),\qquad z-\max(t,a-y)\le v_p(k-j).
$$

For the first inequality assume $t<x$ and put $q=p^{\min(z,x)}$. Sum the heights over columns in one fixed residue class modulo $q$, sampling a unit column at the same offset in each group of $q$ columns. The result times $q$ is $WH$. Each tile of width divisible by $q$ contributes exactly $A$ after multiplication. The remaining contribution $jA$ is divisible by $q p^{a-t}$, because all remaining heights are multiples of $p^{a-t}$. The second inequality follows by transposition, with height exponents $a-z<a-t$.

When $t<x$, also $3\le j\le k-2$.

* Every horizontal line touching the low-exponent set must meet two or more of its tiles, by divisibility of the total width by $q$. Two tiles alone would have identical vertical spans and hence equal heights.
* If $j=k-1$, the first inequality implies $p\mid k-1$, so $p\nmid k$. Then $a=x+y$ and all low-exponent tiles have heights divisible by $p^{y+1}$. Every vertical line must meet the sole remaining tile. That tile spans the width.

Similarly $3\le k-j\le k-2$ whenever $z>a-y$.

Sum the first gap inequality over $t<x$. The cumulative counts $j$ increase strictly, giving $\min(a,x)\le v_p((k-1)!)$. Since $x-a\le v_p(k)$, we have $x\le v_p(k!)$ and likewise for $y$. No prime larger than $k$ can occur. The function `counts` enumerates all admissible exponent multiplicities from zero to $a$, including possible gaps. Taking the product of the per-prime choices enumerates all primitive boards, with only one orientation needed. For $k\le12$, each dimension divides $12!$, so their product fits in signed 64-bit arithmetic. The code stops on a mask or exponent capacity overflow.

## The line relaxation

Give each possible nonspanning tile $(w,A/w)$ a label. Distinct widths permit each label at most once. A row is the set of tiles cut by a generic horizontal line. Its widths sum to $W$. A column is defined vertically with heights summing to $H$. Any row and column share exactly one label. Each has at most $k-2$ tiles, since every transverse line must also visit a tile outside the chosen line, and no single tile can span the board. Lines just inside opposite boundaries are disjoint label sets.

The C++ program enumerates line sets by subset sum. It deletes labels and lines that cannot extend to the required prime profiles. In particular, for mandatory labels and a pool of possible labels, each exponent count must lie between the counts of mandatory and available labels in its bin. A nonmandatory label survives only if a feasible count vector has room for it. Each line must have a compatible transverse line through every label on it. The union of those transverse lines must support the full label set. Repeating these tests preserves every actual solution.

## Explicit conflict model and exact search

The optional `--dense` MILP uses binary variables for labels, lines, boundary lines, and one count vector per prime. Exactly $k$ labels are selected. The selected lines on each axis must have union equal to those labels. Each axis must contain two disjoint selected boundary lines. A row and column whose intersection size differs from one cannot both be selected. Every actual tiling yields such a selection, so infeasibility is conclusive within the exhaustive preprocessor.

The integer check branches on both disjoint boundary pairs, then covers any label present on only one axis by a compatible line on the other. When both unions agree but have fewer than $k$ labels it adds a row with a new label. Each step increases at least one union. Any genuine solution supplies a branch until both axes cover all $k$ labels. The search uses only necessary conditions on line families. A feasible family would require more work.


## Sparse MILP using line thickness

The default model avoids comparing every row with every column. A horizontal line meets some subset of the chosen tiles. As that line moves upward, a pattern $R$ can recur. Let $r_R$ be the sum of the heights of all strips where it occurs. Similarly let $c_C$ measure the combined width of strips with column pattern $C$.

Use binary choices $x_i$ for labels and one binary choice per possible prime multiplicity vector, as above. Require exactly $k$ labels with the chosen prime counts. The thicknesses are nonnegative continuous variables satisfying

$$
\sum_R r_R=H,\qquad \sum_C c_C=W,\qquad
\sum_{R\ni i} r_R=h_i x_i,\qquad
\sum_{C\ni i} c_C=w_i x_i.
$$

For any pair of labels $i,j$ that appear together on some row and some column, use one binary $z_{ij}$ and require

$$
\sum_{R\supseteq\{i,j\}} r_R \le \min(h_i,h_j)z_{ij},\qquad
\sum_{C\supseteq\{i,j\}} c_C \le \min(w_i,w_j)(1-z_{ij}).
$$

In a tiling the two sums measure vertical and horizontal overlap. At least one must vanish. Pairs that never occur together on one axis need no binary. The bound scales with the number of candidate tile pairs. This matters on the 1,260 × 780 board at 13, where 534 row and 466 column patterns give 248,844 possible conflicts. The sparse program there uses 1,436 variables and 859 constraints. It solved all 146 cases. The dense solver comparison at 13 stopped on a slow case, and the [completed dense run at 12](mip-run.txt) can be repeated by passing `--dense`.

The thickness conditions also force any positive row and positive column to share exactly one tile. They share at most one by the pair inequalities. For a positive row, adding the column equations over its labels gives its total width $W$. No column can contribute twice, so every positive column must contribute once. Ordering the strips into a geometric packing is a separate question. Infeasibility of these necessary conditions is enough for the exclusion.
