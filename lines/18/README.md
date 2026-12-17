# Excluding 18 pieces by ordering the strips

**No 18-piece partition survives.** The full computation covered 1,066,008 pairs of primitive dimensions up to transposition. It eliminated 395,090 candidate branches after arithmetic filtering and subdivision. This gives a lower bound of 19 assuming the [previous exclusions](../README.md).

Use `python ../replay.py --k 18 --jobs 3 --mip` from this directory to regenerate all three shards and check the results below. The replay verifies raw and refined stream digests independently, stops on any failing process, and compares the number of network states and the result of every shard with the recorded values. Omit `--mip` for an integer-only run. The numerical MILPs serve as small, separate tests of the path logic.

## Ordered line patterns

The row-thickness model allows arbitrary order. In a real tiling each tile occupies a single uninterrupted interval of rows. The [network formulation](flow.md) enforces that property. Its variables are binary arc flows. The state contains the current row, the depth at which each tile on that row ends, the set of labels used so far and the remaining choices. Common area fixes tile depth once a width has been selected.

The [implementation](../common/path.hpp) tests for a source-to-sink path by exact recursion. The graph can be generated one transition at a time. This is an exact way to decide the unit-flow model. The solver does not materialize the entire arc matrix. It ignores left-to-right order, so the requirement is necessary for a tiling. If there were a surviving row path the code would check the columns and both families together. All tested row networks were already infeasible.

The search assumes the smaller orders have been excluded for equal-area tiles of distinct oriented widths. Normalize to integral lengths with gcd one on each axis. Minimality excludes a spanning tile. These are the hypotheses for the common prime-gap proof. Allowing rotated congruent pieces and square pieces in this lower-bound test preserves every strictly rectangular solution.

Each record from the census describes one remaining set of choices. The line solver must check every record.

## Reproduce

Use GCC with C++17 and libstdc++ for the bitset operations. The census and the line solver use the [same prime-gap recurrence](../common/profiles.hpp).

```sh
set -e
g++ -O3 -march=native -std=c++17 census.cpp -o census
g++ -O3 -march=native -std=c++17 refine.cpp -o refine
./census 0 3 > cases.0
./census 1 3 > cases.1
./census 2 3 > cases.2
python3 audit_stream.py cases.0 cases.1 cases.2
awk '$3 < 128' cases.0 cases.1 cases.2 > small
awk '$3 >= 128' cases.0 cases.1 cases.2 > large
./refine < large > replacements
cat small replacements > solver-input
g++ -O3 -march=native -std=c++17 ../common/solver.cpp -o solver
./solver 18 < solver-input
```

The three census commands can run concurrently. They partition the ordered stream of board dimensions by zero-based ordinal modulo three. A single invocation of `./census` without arguments visits the entire stream. The same record can arise through more than one branch. The audit checks each row, verifies that the shards have disjoint board sets and computes a SHA-256 digest of each bytewise-sorted multiset.

Each output row gives $W,H,n,f$ followed by $n$ distinct candidate widths, the first $f$ mandatory. The height for width $x$ is $A/x$ with $A=WH/18$. The solver uses fewer than 128 labels per record. For larger records, `refine.cpp` reconstructs the profiles on the restricted pool, preserves the mandatory labels and repeats the tests at seven with a larger budget. Replace every large record with its complete output, possibly empty. The processor fails on invalid input, an exhausted refinement budget or any replacement with 128 or more labels. Check all exit codes.

The census reports statistics to standard error. The field `b` counts all visited positions, even on a shard. The field `sampled` counts positions assigned to the current shard. The field `peak` records the largest original divisor pool. The fields `tested` and `early` count boards entering the label filters and reaching the last branching stage respectively. The field `huge` counts expensive scans skipped while retaining the larger search branch. The fields `visits` and `to7` count calls to the arithmetic recursion and the tests at seven. The field `ok` counts emitted records, `over` counts records with at least 128 labels and `big` gives the largest emitted label count. The program returns an error if the number of board positions differs from 1,066,008 or writing output fails.

## Board dimensions and capacity

Each prime gives a finite collection of ordered pairs of exponents in the primitive board dimensions. A width multiplicity vector counts selected widths in each exponent bin. Apply both orientations of the prime-gap bounds to each pair of consecutive occupied bins. The independent bottom-up check in `audit18.py` gives the following counts.

| Prime | Exponent pairs | Largest sum of exponents |
|---:|---:|---:|
| 2 | 94 | 15 |
| 3 | 42 | 8 |
| 5 | 10 | 3 |
| 7 | 6 | 2 |
| 11 | 3 | 1 |
| 13 | 3 | 1 |
| 17 | 1 | 0 |

There are 2,131,920 ordered pairs of board dimensions, including 96 squares. Retaining $W\ge H$ leaves $(2,131,920+96)/2=1,066,008$ boards. The upper bound on $WH$ is 188,305,108,992,000. The short sums and signed combinations of dimensions used here fit in 64-bit signed integers.

The common area divides $2^{14}3^6 5^3 7^2\cdot 11\cdot 13$. Of the 5,040 divisors of this integer, at most 1,155 fit in any interval with ratio strictly smaller than 18. The audit checks this by a sliding window. All candidate widths satisfy $W/18<x<W$, since no tile spans a board dimension. The 1,156-bit masks therefore suffice. The code also checks capacities at runtime.

For any required subset and available superset, each prime must admit a multiplicity vector between the required and available counts in each bin. If every viable vector uses only the required count, remove the other labels in that bin. If every viable vector needs the full available count, every label in the bin is mandatory. The actual tiling supplies a compatible vector at each step.

## Large primes and projection tests

For each prime considered below, orient the board so the prime divides $W$. Swap the axes whenever needed.

At 13, exactly five tiles have width divisible by 13. At 11 there are seven exceptional tiles. Their exact current equations come from contracting the connected group of the other tiles. At least one horizontal boundary consists entirely of exceptional tiles, so their widths include a subset summing to $W$. The [contraction and fan proof](CONTRACTION.md) derives these conditions and the remaining projection tests. There are 7 systems at 13 and 267 at 11. The program uses the union of supports from earlier necessary conditions when generating the later ones.

## Three or four exceptional tiles

The following exponent profiles, up to transposition, explain when these tests apply. The table for five shows only the case using the triple test.

| Prime | Exponents of $W,H$ | Multiplicities of successive width exponents | Required choices |
|---|---|---|---|
| 5 | $(3,0)$ | $(5,5,5,3)$ | Three widths divisible by 125 |
| 7 | $(1,0)$ | $(7,11)$ or $(14,4)$ | Seven unit widths or four multiples of 7 |
| 7 | $(2,0)$ | $(7,7,4)$ | Seven unit widths and four multiples of 49 |
| 7 | $(1,1)$ | $(7,4,7)$ | Seven unit widths and seven unit heights |

For the three- and four-label tests let $D$ be 125, 7 or 49 as specified. In those branches the heights coprime to $p$ belong exactly to the widths divisible by $D$. Join the actual horizontal endpoints of each such tile by an edge carrying its height as a current to the right. Include a marked edge $W\to 0$ carrying $H$. Omitted heights vanish modulo $p$, so every vertex has balanced currents modulo $p$. Every included current is nonzero. Distinct widths preclude parallel edges and a spanning tile would be needed for an ordinary edge parallel to the marked edge. Thus this simple graph has minimum degree two and at most five edges. It is connected because each nonempty component would need at least three edges. Its only possibilities are a cycle or two triangles sharing an edge.

Write $a_i=y_i/H$ modulo $p$. For a cycle the ordinary edges trace a path from zero to $W$. The first and last edges go to the right. Every $a_i$ equals its path sign and the signed widths sum to $W$. Three ordinary edges allow only this case. At four ordinary edges the program also includes the following two cases of a shared edge.

* When the shared edge is the marker, two paths of length two each sum to $W$. On each path the normalized heights agree. Since $(x_i/D)a_i=(W/D)/18$ modulo 7 and $18\equiv4$, the common current along either path must be $1/2=4$ modulo 7.
* Otherwise the ordinary edges comprise a series edge, a direct branch, and a two-edge branch in parallel with the direct branch. The series edge carries normalized current one. The direct branch width and series width sum to $W$. The same reduced width identity gives normalized current $1/3=5$ through the direct branch and $2/3=3$ through the two-edge branch. On that branch one edge is incident to a terminal and its path sign must be positive. The other may have either sign. The signed widths sum to the direct branch width.

The code enumerates exactly these arithmetic choices. `verify18.cpp` separately constructs every ordered simple marked graph of the relevant sizes with all its modular coordinate assignments. It checks that the arithmetic rules keep every compatible assignment on synthetic representative lengths.

## Seven unit widths and small groups

For a group of seven widths coprime to seven use all five alternatives of the [signed residue proof](../17/residue-cuts.md). After multiplying residues by a common unit let $S_j$ denote the sum of heights in class $\pm j$ with the corresponding signs. The alternatives with class sizes $(4,3,0)$ and $(6,0,1)$ give additional pair identities. In the first, the four first-class values split into two pairs of signed sum $-S_2$. In the second, six first-class values split into three pairs of signed sum $-S_3$. The independent check in `verify_seven.py` verifies these identities on all possible seven-edge graphs with modular potentials.

For this check, the seven tiles give a simple graph on their vertical endpoint coordinates. Each height is divisible by the full power $p^a$ dividing $A$. The other tiles have widths divisible by $p$. As in the contraction proof, each connected component of the seven edges contributes a multiple of seven edges, by summing the width balances weighted by translated vertical coordinates divided by $p^a$. The board current also vanishes modulo seven. Hence there is one component. Dividing its vertical coordinates after translation by $p^a$ gives modular potential differences proportional to reciprocal widths. Minimum degree two and simplicity allow five to seven vertices. The script normalizes an edge to potential difference one and checks signed identities as equalities of formal sums of edge differences.

The unrestricted scan in `seven18.hpp` joins exact partial sums. A complete cached list can be restricted to any smaller pool. If at least three unit labels are mandatory, `fixed7.hpp` uses the common necessary equation $S_1+2S_2+3S_3=0$ to join at most four missing labels in two halves. The full identities are then checked. Exhausting a scan budget discards the incomplete list and preserves the parent branch for downstream search.

The final procedure in [the small-prime code](../17/small.hpp) applies up to three rounds of the profile bounds, the parity, three- and five-unit tests, and the cross-prime maximum multiplicity test proved in [the signed residue notes](../17/residue-cuts.md). It tests a small unit group when its size is fixed across compatible profiles, and tries missing labels only when there is at most one missing, or two missing from at most 20 available options. All successful completions contribute to the retained union. None of these tests requires that the small prime be coprime to 18.

Each arithmetic choice fixes the selected labels in its domain and removes the other labels there. Taking the union of all viable pools before branching is safe because the actual choice of any tiling contributes all its labels to that union. Every arithmetic restriction is a necessary condition. The downstream search must still test all surviving records.

## Checks

```sh
python3 audit18.py
python3 ../17/residue_cuts.py
python3 ../16/verify_seven.py
python3 contract.py
g++ -std=c++17 -O1 test_exceptional.cpp -o test_exceptional
./test_exceptional < witness.txt
g++ -std=c++17 -O1 audit_contraction.cpp -o audit_contraction
./audit_contraction
g++ -std=c++17 -O1 test_projection.cpp -o test_projection
./test_projection
g++ -std=c++17 -O1 verify18.cpp -o verify18
./verify18
g++ -std=c++17 -O1 verify_small.cpp -o verify_small
./verify_small
```

The small-prime test uses the published [24-piece partition](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle) with additional optional labels. The census does not use this partition.

The regenerated rules matched the supplied header byte for byte. The generator also writes the witnesses used by the tests. The projection test passed 2,880 synthetic cases. The independent seven-edge check found all five identities. The scan checks passed five positive examples, 35 exhaustive comparisons on small pools, 3,058 joins with mandatory labels, and all 24 admissible assignments from the short marked-edge check. The small-prime test retained the true set in 120 trials across the two orientations.

For a short reproducibility check, `./census 127 1009 > sample` visits 1,057 assigned boards and emits 964 records from seven boards, each with at most 64 candidate widths. The SHA-256 digest from `python3 audit_stream.py sample` is `7f9a466a3b301a9b4ee48deb3384ada8f897a41ece9c0630bdaeea87cbd65337`.

## Results of the full census

All three processes completed with exit status zero. Each processed 355,336 distinct board positions. The record audit validated the dimensions, forced prefix length and label distinctness of every row, and found no board shared between streams.

| Shard | Rows | Distinct boards with output | Largest domain | Large rows | Replacements |
|---:|---:|---:|---:|---:|---:|
| 0 | 130,059 | 3,399 | 168 | 4 | 200 |
| 1 | 137,473 | 3,474 | 165 | 2 | 1 |
| 2 | 125,158 | 3,485 | 174 | 122 | 2,327 |
| Total | 392,690 | 10,358 | 174 | 128 | 2,528 |

All original streams and replacement streams passed the record audit. Merging the 128 large inputs and refining them in one invocation reproduced the concatenated replacements byte for byte. The largest replacement had 93 candidate widths. After substituting the replacements, `python3 audit_stream.py solver-input` reports 395,090 rows, 10,351 distinct boards and at most 100 candidate widths. The following hashes include repeated records and are independent of record order.

| Stream | SHA-256 of sorted records |
|---|---|
| `cases.0` | `52b12331e560ebf85e10020a43f8ff8a3d93f88cd6084004eadd17a3ba21b90f` |
| `cases.1` | `1b3ea6c62cafaa156f494109c99ab7c1b4fc42d767880614c472b3008183b2a8` |
| `cases.2` | `e88322af6d3e5104791d1e3d1bf62cc6d75b8e712f85b0d933e56fa25a1bdafa` |
| `solver-input` | `f2f13ed82a7e85b7814cc65e549949b8a2f6b46c3a482eda9a55856949385fe3` |


## From the census to the lower bound

The [recorded search](line-run.txt) used separate calls for the ordinary records and replacements in each shard. The replay combines them before calling the solver. Counts below include both. Different branches can correspond to the same board.

| Shard | Records after refinement | After individual label support | Reaching row network | States visited | Paths reaching top |
|---:|---:|---:|---:|---:|---:|
| 0 | 130,255 | 124,068 | 60,676 | 117,957,982 | 0 |
| 1 | 137,472 | 130,860 | 65,852 | 128,109,067 | 0 |
| 2 | 127,363 | 121,753 | 61,528 | 134,852,762 | 0 |
| Total | 395,090 | 376,681 | 188,056 | 380,919,811 | 0 |

The [shared solver](../common/solver.cpp) uses the [profile and line tests from 16](../16/) with the 18-piece bound of 11 labels on a line. Before the sweep it checks that the union of compatible rows supports every mandatory label and can still contain a valid 18-label set. The source-to-sink test applies to the remaining 188,056 branches. No branch reached the column pass. The state count includes visits along different histories.

There are no residual boundary MILPs at this count. The [independent test](sweep_oracle.py) verifies the transition rule against complete enumeration of start times and, with `--mip`, against a different binary formulation on 103 small interval instances. It also checks the two orientations of the known construction. The reference is used only for the positive controls.
