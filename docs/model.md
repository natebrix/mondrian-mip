# Three approaches to the strict rectangular problem

The objective is to minimize the number of tiles $k\ge 2$. The board and tiles have positive integer sides and integer coordinates. Edges are parallel to the board. The board and every tile must be nonsquare. The interiors must be disjoint, the union must cover the board, and tiles must all have the same area and be pairwise noncongruent even under rotations and reflections.

## Why distinct widths suffice during discovery

Equal areas make equal widths equivalent to equal heights. For a fixed board, comparing only widths could miss a rotated copy. When both board dimensions are free, however, one may scale the two axes separately. Normalize to a rational square, or any other convenient aspect ratio. If the widths are distinct, clear all denominators and let the resulting height be $H$. Multiplying every horizontal length by $H+1$ makes all widths larger than every height. The board and tiles are nonsquare and no rotated matches remain. This transformation preserves the tile count and equality of areas.

The code uses smaller scale factors. It divides each axis by its own greatest common divisor and tries positive integer scale pairs by increasing product. This minimizes the board area for that affine pattern. It makes no claim about area across different patterns. The first primitive solution is 16,128 by 6,600, with two rotated pairs. Doubling the vertical coordinate works. The result has 48 distinct tile side lengths.

## 1. Practical search by projection

[search.py](../search.py) tries successive values of $k$. Each subproblem fixes the candidate tile area $A$ and temporarily uses a board $W\times H$ with $WH=kA$. For each directed interval $e=(a,b)$ with $a<b$ define

$$
w_e=b-a,\qquad h_e=A/w_e.
$$

When a vertical sweep passes $x$, every tile either starts, ends, continues, or is absent. The total height is constant. Thus a choice of intervals must satisfy

$$
\sum_{e=(a,x)}h_e=\sum_{e=(x,b)}h_e \quad (0<x<W).
$$

A **configuration** $c$ is a set of incoming and outgoing intervals at a single coordinate $x$ satisfying this equality. During enumeration, require a positive total height of at most $H$ on each side and no duplicate widths in the configuration. A single input and a single output would have equal widths. Every used interior coordinate therefore has at least three incident intervals. An interval incident at an internal endpoint must have support there. Repeat this deletion rule to a fixed point.

### Binary MILP

Use one binary variable $z_{xc}$ per configuration at $x$. At the left boundary each configuration is a single outgoing interval. Multiple boundary variables may be selected. At the right boundary there are no variables. Write $u_e$ for the sum of selected configurations that start interval $e$ and $v_e$ for the sum that end it. These are linear expressions.

| Requirement | Linear constraint |
| --- | --- |
| At most one configuration at each interior coordinate | $\sum_c z_{xc}\le 1$ |
| Match both ends of each interval with $b<W$ | $u_e=v_e$ |
| Fill the left side | $\sum_{e=(0,b)} h_e u_e=H$ |
| Use each width at most once | $\sum_{e:w_e=w}u_e\le 1$ |
| Select exactly $k$ tiles | $\sum_e u_e=k$ |

The right boundary sum follows from conservation. Piece count is redundant given the area and conserved height but is cheap to impose. The objective within each count is feasibility.

### Recover vertical positions

The MILP enforces linear balance without choosing the stacking order. The exact packing subproblem keeps a fill depth for each elementary horizontal interval. At the leftmost column having minimum depth, any tile covering the first gap must start at that column and depth. An earlier start would overlap a filled column. A later start would leave the gap. Each possible tile is tried if its complete width has the same fill depth. The recursion terminates because each step uses one tile.

If the selected configuration set $S$ cannot stack, add $\sum_{j\in S}z_j\le |S|-1$ and reoptimize. This cut is safe because each selected column starts at least one tile and the count is fixed. No strict superset can be feasible. The regression test supplies a balanced but unstackable synthetic projection to exercise this path.

[The optional exact audit](../audit.py) traverses the same finite configurations with integer operations and no MILP solver. It starts each connected interior component at its smallest coordinate, then chooses configurations that satisfy outstanding interval endpoints. An interval's width identifies it uniquely. Completed candidates use the same packing routine. This checks MILP decisions after preprocessing. It cannot detect a missing candidate in preprocessing.

### The bounded catalog

These restrictions are deliberate computational choices informed by the 24-piece example. They do not follow from the global denominator theorem.

1. Set $f=\lfloor k/2\rfloor!$. Enumerate positive $v\le 300$ dividing $f$ with $\gcd(v,k)=1$. Set $H=kv$.
2. Use denominators $q\le4k$ dividing $f$ and coprime to $v$. Let $D$ be their least common multiple. Set $W=kD$ and $A=DH$.
3. Consider reduced fractions $p/q$ in $(1,k)$ with $p$ dividing $H$. A tile has width $Dp/q$ and height $Hq/p$, both integers. This omits spanning tiles.
4. The candidate horizontal coordinates are $0,W$ and both $w$ and $W-w$ for widths generated with $q\le2k$. Keep only intervals whose endpoints belong to this set.
5. Allow at most four tile starts and ends **combined** at any one interior horizontal coordinate. This counts incidences even if the vertical seams there are disconnected. There is no boundary degree cap.

The default limits can be adjusted with `--max-v`, `--width-factor`, `--cut-factor` and `--degree`. Raising them can be expensive. Increasing those four switches alone does not remove the divisibility restrictions. At $k=24,v=275$, there are 179 candidate widths and 289 coordinates before pruning. The winning MILP has 69,438 nonzero entries.

## 2. Sparse corner model

[frame.py](../frame.py) works on a temporary $1\times k$ board with unit-area tiles. It enumerates a six-tile outer pattern and alternating strips, then tries to complete a remaining region made of three adjoining horizontal bands. The geometry and the local denominator bounds are specific to this search. It uses an affine normalization of the open region and adds its boundary coordinates to a small grid of rational numbers.

A candidate placement is represented by a binary variable. Use signs $+1$ at its upper-left and lower-right corners, $-1$ at its other two corners. At every grid point, the selected variables must sum with these signs to the signed corners of the target bands. Taking two prefix sums recovers the coverage multiplicity of every elementary cell. A further row for each width prevents repeats and the candidate generator excludes all fixed widths. Each column has five nonzero coefficients.

The [recorded run](../examples/frame-run.txt) screened 142 frames below 24 pieces. Frame 165 had six outer tiles and seven strips, with 6,985 possible placements for the remaining eleven pieces. This is a separate rediscovery of the rectangular layout, subject to its own template restrictions.

## 3. Complete finite MILP

[complete.py](../complete.py) uses the [factorial denominator theorem](https://github.com/platers/mondrian-problem/blob/9d2c7c69972b861fa1f1e8fc67d01ccae348d052/perfect/Reductions.md). Normalize both axes to a square and clear denominators. The theorem puts all normalized tile widths and heights on the $1/k!$ grid. Tile coordinates are sums of lengths along lines through their interiors, so the same bound holds for coordinates. Therefore a search on the single integer square $F\times F$ for $F=k!$ suffices for every possible strict rectangle at that count. Use `--universal` for this mode.

For the **first feasible count**, a width-distinct tiling cannot have a spanning strip. Deleting one leaves at most two rectangles, at least one with two or more tiles. Otherwise the only remaining tiles would span the same direction and repeat the strip dimension. A multi-tile remainder would already give a smaller strict example by the scaling argument. Thus the upstream shorter bound $F=k(k-2)!$ applies when seeking a minimum. This is the default mode. As a test of arbitrary counts without assuming minimality, use the universal mode.

The board contains $k$ integer tiles of area $M=F^2/k$. Containment and pairwise separation imply coverage because total area is exact. Strictly order widths to remove tile permutations. The model has no prescribed layout or coordinate pool.

- Write each coordinate and length in base 32. Use ordinary addition with carry and zero final overflow.
- For each bit $b$ of a width digit and each height digit $d$, introduce $z$ with $0\le z\le31b$ and $0\le d-z\le31(1-b)$. Then $z=bd$. Convolve the digits with integer carries and fix the product digits to those of $M$.
- A digit subtraction with binary borrows returns whether a comparison fails. For two rectangles, require that at most three of the four possible separating comparisons fail.

The largest absolute matrix coefficient is 32. The default 23-piece model has 43,079 columns and 85,375 rows. Constructing it is inexpensive. Solving it to proven infeasibility at that scale remains open in this implementation. The validation script checks a supplied assignment with integer matrix arithmetic for both 24-piece grids. It does not solve those large models from scratch.

## Scope of minimality

A smaller strictly rectangular tiling would normalize to a rational equal-area tiling with distinct widths. The [published enumeration](https://github.com/platers/mondrian-problem/blob/9d2c7c69972b861fa1f1e8fc67d01ccae348d052/perfect/search/Minimum.md) excludes this larger class through 23, allowing rotated pairs after normalization. [The rectangular project's scope note](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/blob/main/minimality/README.md) records the replay and what was formalized. A [separate implementation in this repository](../proof/) reproduced the full exclusion with plantri 5.8 and exact modular propagation on the edge-choice integer programs. It uses the published mathematical strategy. The [line-pattern approach](../lines/) excludes 2–18 with exact preprocessing and integer tests of necessary MILP constraints. It includes [Boolean proofs on the remaining boards at 12–13](../certificate/residual.md) and [separate checks on the residual models at 14–17](../lines/boundary/) and a [network flow formulation at 18](../lines/18/flow.md).
