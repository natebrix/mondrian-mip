# A checkable exclusion through ten tiles

This certificate rules out **all integer board dimensions for 2 through 10 tiles** using a necessary 0–1 linear model. It concerns the minimum number of tiles over all strictly rectangular boards. This is a small-scale test of an independent proof route. It does not reach the [published bound through 23](https://github.com/platers/mondrian-problem/blob/main/perfect/search/Minimum.md).

The [additional proofs at 12 and 13](residual.md) use the separate [primitive-board preprocessor](../lines/). Its filters alone eliminate all boards through 11.

## Replay

Run in the directory containing these files with Python 3.10 or later.

```sh
python -I line_certificate.py ten.json
```

The checker requires only the standard library. It regenerates the candidate boards and constraints, demands one proof per surviving board in the computed order, and checks each derived clause. A missing board, invalid derivation, missing contradiction or extra proof fails the check. No SAT or MIP solver is called in replay mode.

| Count | Boards after integer preprocessing | 0–1 inequalities | RUP steps |
| ---: | ---: | ---: | ---: |
| 2–6 | 0 | 0 | 0 |
| 7 | 4 | 561 | 8 |
| 8 | 5 | 1,060 | 10 |
| 9 | 113 | 122,014 | 510 |
| 10 | 370 | 4,891,461 | 3,334 |
| **Total** | **492** | **5,015,096** | **3,862** |

As a separate comparison, `python line_mip.py` solves the 492 clausal models as ordinary binary linear programs with SciPy/HiGHS. All 492 returned infeasible. The integer checker above verifies the proofs independently of those statuses.

To generate a new proof with the optional [PySAT](https://pysathq.github.io/) interface to Glucose, use a separate virtual environment.

```sh
python -m pip install python-sat==1.9.dev27
python line_certificate.py new.json --make --through 10
python -I line_certificate.py new.json --through 10
```

Generation also verifies every proof before writing it. The JSON representation has one record per board, containing the count, width, height and a list of clauses. Positive integers denote Boolean variables, negative integers their negations. An empty list denotes contradiction.

## Why the board list is exhaustive for a putative minimum

Suppose the first feasible count were at most ten. We permit rotations to coincide after normalization and require only distinct widths. This relaxation is equivalent for the minimum over all board sizes, since scaling the horizontal axis by more than the board height makes every width exceed every height. If a tile spans a board dimension, choose any nonempty side of it. This side is a smaller tiled rectangle with at least two pieces because a lone remaining tile would repeat the spanning dimension. This contradicts minimality. Thus no tile spans a dimension at the first feasible count.

Divide every width by their common greatest divisor, and independently do the same with heights. The coordinates scale integrally because they are sums of tile lengths on lines through tile interiors. Write $W,H$ for this primitive board, $k$ for its count and $A=WH/k$ for each primitive tile area. We use two results from [the platers denominator reductions](https://github.com/platers/mondrian-problem/blob/9d2c7c69972b861fa1f1e8fc67d01ccae348d052/perfect/Reductions.md).

- The reduced-area theorem gives $A\mid(k-1)!$.
- The shorter denominator theorem without spanning tiles gives $W,H\mid k(k-2)!$. Indeed each width divided by $W$ becomes integral upon multiplication by this factor, and the widths have gcd one. The same applies to heights.

The square hypotheses of those results apply by scaling the original axes independently to an integer square. Primitive reduction cancels those multipliers. Transposition allows $W\le H$. Hence `boards()` can enumerate every possibility by trying each permitted $A$ and every factorization $WH=kA$.

## Integer preprocessing

A possible width $d$ divides $A$ and must satisfy $d<W$ and $A/d<H$. The surviving widths must include at least $k$ values and have gcd one and lcm $A$. Indeed the gcd of the corresponding heights equals $A$ divided by the lcm of the widths. For every used width there must be a horizontal line with that tile among a subset of distinct widths summing to $W$, and a vertical line giving the analogous height sum. Bitset subset-sum tests remove unsupported widths to a fixed point. Deleting a width in this way cannot remove an actual solution because the lines of a solution support every used tile simultaneously.

## Clausal 0–1 linear relaxation

For each width keep a binary variable indicating use. Enumerate every horizontal pattern (a subset summing to $W$) and vertical pattern (the corresponding heights sum to $H$), with a binary variable indicating occurrence of each. A clause is the single linear inequality that the sum of its positive literals $x_i$ and negative literals $1-x_i$ is at least one.

1. At least one tile occurs. Each used tile occurs in some row and some column, and each occurring pattern activates all its tiles.
2. A row and column may both occur only if they share exactly one tile. Choose generic lines avoiding all edges. They intersect in one tile, and every common tile must contain this same intersection.
3. For each prime dividing $A$, some used width and some used height avoid the prime. This expresses primitivity.
4. For selected widths $d_i<d_j$, a row must contain tile $i$ without $j$ because $A/d_i>A/d_j$. A column must contain $j$ without $i$ by the width inequality. This asymmetric condition adds two valid inequalities per pair.

The Boolean relaxation deliberately omits exact cardinality and geometric order. Every actual tiling satisfies it, so an infeasibility certificate excludes the board. A feasible Boolean assignment would require additional investigation.

## Checking reverse unit propagation

For each proposed clause the verifier assumes all its literals false. Until a contradiction occurs, a clause with all but one literal false forces its remaining literal true. A contradiction proves that the clause follows from previously accepted clauses. The checker retains every accepted clause, ignores proof-deletion hints during generation and requires the final empty clause. All operations use integers and Boolean logic.

The trusted components are the mathematical reductions above, the Python constraint generator, and the short RUP checker. No upstream graph census, floating-point solver status or stored tiling enters the proof. The number of transversal patterns can grow rapidly, so care is needed when increasing the limit.
