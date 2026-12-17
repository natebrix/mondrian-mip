# Primitive boards and necessary choices at 17 pieces

This is the census stage of the 17-piece exclusion. It assumes that the smaller counts have been excluded for equal-area tiles with distinct oriented widths. It passes remaining cases to the line solver. A surviving census record need not admit a tiling.

**All 17-piece cases were excluded.** From the repository root, run `python lines/replay.py --k 17` to check the census, the [shared line solver](../common/solver.cpp), both oversized records and the independent boundary check. Add `--mip` for the compact HiGHS runs. The commands below expose the intermediate steps for inspection.

## Run the census

Use GCC with C++17 and libstdc++ for the bitset operations. The shared header `../common/profiles.hpp` supplies the prime gap recurrence. From this directory run

```sh
g++ -std=c++17 -O3 -march=native census.cpp -o census
./census > cases
```

For three shards, run the following commands separately, or run them concurrently. The solver must check all three streams.

```sh
./census 0 3 > cases.0
./census 1 3 > cases.1
./census 2 3 > cases.2
```

The census traverses primitive board dimensions in a deterministic order. For a shard indexed by $j$ among $m$, it processes exactly those boards whose zero-based ordinal is $j$ modulo $m$. This accounts for every board once. Each line of standard output gives $W,H,n,f$ followed by $n$ candidate widths, with the first $f$ mandatory. Heights are determined by $A=WH/17$. Different choices for a board may lead to the same record. Overlap is harmless and the solver may check such a record more than once.

On standard error, `b` counts all board positions across the traversal, even for one shard. The counts `tested` and `base` refer to boards assigned to this shard that pass initial filtering. The field `early` counts those reaching the final branching stage. The field `huge` counts expensive local seven-group tests skipped while retaining their parent branches. The fields `visits` and `to7` count visits to the recursion and calls to the two-axis test at seven. The field `ok` counts emitted cases, `big` gives the largest emitted domain, and `over` counts domains of 128 or more labels. The program returns an error if the board count differs from 1,035,180 or output fails. Records with 128 or more labels require the following refinement before the line solver can read them.

### Refining large domains

The census can emit a domain too large for the 128-bit mask used in the downstream line search. Partition the records by their label count and run the following stage before line solving. For an unsharded run, substitute `cases` for `cases.0 cases.1 cases.2`.

```sh
g++ -std=c++17 -O3 -march=native refine.cpp -o refine
awk '$3 < 128' cases.0 cases.1 cases.2 > small.cases
awk '$3 >= 128' cases.0 cases.1 cases.2 > large.cases
./refine < large.cases > replacements
cat small.cases replacements > solver-input
```

Check every exit code. Refinement reconstructs the prime profiles from the given board and keeps each supplied mandatory label and all prior restrictions on the domain. It repeats the choices at seven on both axes without the cache and with a larger budget. Reapplying a necessary condition to a previously restricted domain is safe. Each genuine tiling supplies the same particular arithmetic choices and must survive at least one refined branch. A record with no replacement is therefore excluded. Refinement returns an error on malformed records, if a budget is exceeded or if a replacement still needs 128 labels. No such failure is treated as an exclusion.

## Primitive dimensions

Apply the common normalization and prime-gap proof. All dimensions are positive integers with gcd one on each axis. Minimality excludes any spanning tile. No distinction between two congruent shapes after rotation is needed for a lower bound, because every strict solution has distinct oriented widths.

The program keeps one orientation with $W\ge H$. The following table gives the number of possible ordered exponent pairs for each prime and an upper bound on their sum. The independent recurrence in `audit17.py` computes these figures.

| Prime | Pairs | Largest exponent sum |
|---:|---:|---:|
| 2 | 71 | 12 |
| 3 | 27 | 6 |
| 5 | 10 | 3 |
| 7 | 6 | 2 |
| 11 | 3 | 1 |
| 13 | 3 | 1 |
| 17 | 2 | 1 |

At 17 the only pairs are $(1,0)$ and $(0,1)$, so there are no fixed points of transposition. The table gives $71\cdot27\cdot10\cdot6\cdot3\cdot3\cdot2/2=1{,}035{,}180$ boards. It also bounds $WH$ by $2^{12}3^65^37^2\cdot11\cdot13\cdot17 < 2^{46}$. The short sums of dimensions fit in signed 64-bit integers. The census checks capacities before using its 512-bit label masks and exponent bins.

Every divisor $x$ of $A$ with $x<W$ and $y=A/x<H$ is a possible label before filtering. Record width exponents for each prime. The height exponent at the same prime is the area exponent minus the width exponent. For a set of forced labels and a larger set of available labels, `trim` tests whether each prime has an allowed multiplicity vector between the forced and available counts in every bin. An optional label cannot be selected if all compatible vectors in that bin reach only the forced count. If the available count is needed by every vector, the final test can force every label of the bin. A real tiling supplies a compatible vector for every prime.

## Choosing exceptional labels

The tests are symmetric in the axes. For this explanation suppose the prime divides $W$.

**Thirteen.** By the gap condition exactly 13 widths are units modulo 13, and the other four widths are divisible by 13. The projected four-edge proof for the 15-piece case applies with $p=13$. For clarity, include an edge $W\to0$ carrying current $H$. The four ordinary edges have their actual horizontal endpoints and carry their heights, oriented to the right. These currents balance modulo 13 at every vertex. All five currents are nonzero. Distinct widths and no spanning tile make the graph simple. Minimum degree two then leaves a five-cycle or two triangles sharing one edge.

Write $a_i$ for the tile height divided by $H$ modulo 13. Each reduced width satisfies $(x_i/13)a_i=(A/13)/H$ modulo 13. On a cycle the ordinary edges form a path from zero to $W$. The signed widths add to $W$, with first and last signs positive and each $a_i$ equal to the path sign. If the marked edge is shared by both triangles, each two-edge path has two equal normalized currents and widths summing to $W$. The reduced width identity forces equal current on both paths, so all four currents are $1/2$. Otherwise the ordinary edges consist of a series edge, a direct branch and a two-edge branch in parallel with the direct branch. The series current is 1. The two parallel branches have the same signed width sum, so the two-edge branch carries twice the direct current by the reduced width identity. Their currents are $2/3$ and $1/3$. The branch edge at the terminal runs in the positive direction and the other can run either way. The code uses residues $1/2=7$, $1/3=9$, $2/3=5$ modulo 13. The preliminary pass keeps the union of viable labels. The later pass branches on the complete groups.

**Eleven.** There are six exceptional widths divisible by 11. The [exceptional tile calculation](exceptional.md) checks exact linear systems derived from the possible intervals of these six labels. It keeps 63 residue lists and 163 systems. The preprocessor branches on compatible six-label groups using `fast_exceptional.hpp`.

**Seven.** Apart from the transposes, the possible board exponents and counts of widths of each exponent are

| Exponents of $W,H$ | Width multiplicities | Necessary groups |
|---|---|---|
| $(1,0)$ | $(7,10)$ or $(14,3)$ | Seven units or three nonunits |
| $(2,0)$ | $(7,7,3)$ | Seven units and three multiples of 49 |
| $(1,1)$ | $(7,3,7)$ | Seven unit widths and seven unit heights |

For both occurrences of a three-label group, the other 14 heights vanish modulo seven. The group consists precisely of labels with height coprime to seven. Project these edges and the marked edge as above. The only simple graph with four edges and minimum degree two is a four-cycle. Consequently the three signed widths add to $W$, the outer two positively, and the three normalized heights equal their path signs modulo seven. The group is selected among multiples of seven or 49 according to the table.

For seven unit widths, use the [signed residue calculation](residue-cuts.md) with all five alternatives. In the two cases with sizes $(4,3,0)$ and $(6,0,1)$ we also use exact pair sums. After normalization, the former has two edges between residues 0 and 1, two between 1 and 2, and three between 0 and 2. Thus the first class splits into two pairs, each of signed sum $-S_2$, by actual height balance at the residues. The latter has two edges between each consecutive pair along $0,1,2,3$ and one between 0 and 3. Its first class splits into three pairs, each of signed sum $-S_3$. Distinct heights imply two different pairs of the same signed sum cannot share just one label. The independent graph audit in `../16/verify_seven.py` checks all five identities by enumerating the seven-edge graphs and modular potentials described in the 16-piece proof.

## Combining the tests safely

A domain is the set of candidate labels in the specified arithmetic group. Each possible option lists its exact selected members in that domain. A branch forces the chosen members and removes precisely the other labels of the domain, then reapplies profile bounds. Before branching, a union of the surviving pools over options can also safely shrink the global pool. The actual choice from any genuine tiling witnesses every one of that tiling's labels in such a union. This justifies the initial passes for 13, 49 and the cached seven-label options.

For small domains, `prepare7` precomputes options. Larger sets are tested again within each branch. Crossing a size or enumeration budget skips the affected filter and preserves a larger candidate set. In particular, a truncated list is never treated as a complete list of choices.

The last stage in `small.hpp` applies up to three further rounds of profile and [signed residue tests](residue-cuts.md). It uses the following conditions when all compatible profiles agree on the unit count.

* Up to eight odd widths have heights that can be split into equal sums by horizontal endpoint parity.
* Three unit widths at three have zero signed height sum. Six have zero sum or three disjoint pairs of identical signed sum.
* Five unit widths at five have signed class sizes $(5,0)$ or $(4,1)$ with $S_1+2S_2=0$ under some scaling.

The code enumerates missing labels when none or one is missing, or when two are missing from a pool of at most 20 optional labels. Otherwise it omits this check. When it does enumerate, it retains all optional labels participating in any successful completion.

Finally fix a prime $p$ dividing $W$ and another prime $q$. Among selected $p$-unit widths the largest $q$-exponent must occur at least twice. Otherwise the corresponding height has a unique least $q$-exponent and cannot cancel in exact height balance at its endpoint residue modulo $p$. If a unit width is forced, the eventual maximum must be at least the highest forced exponent. The code checks for a bin at or above this threshold containing at least two available unit widths. It also checks the transposed condition.

## Reproducibility checks

```sh
python3 audit17.py
python3 residue_cuts.py
python3 ../16/verify_seven.py
python3 generate.py
g++ -std=c++17 -O3 test_exceptional.cpp -o test_exceptional
./test_exceptional < witness.txt
g++ -std=c++17 -O3 verify17.cpp -o verify17
./verify17
g++ -std=c++17 -O3 verify_small.cpp -o verify_small
./verify_small
```

The small-prime positive test uses the [known 24-piece solution](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle) with optional labels added to its candidate pool. Those data are confined to `verify_small.cpp`. The census neither reads nor presupposes the 24-piece solution.

The generated exceptional table matched the supplied header byte for byte. Direct evaluation and the two lookup implementations agreed on 100 synthetic pools and 163 witnesses, one for each system. All five constructed seven-unit examples and the 35 direct subset comparisons passed. The small-prime test preserved the witness and forced no false label across both orientations in 120 trials.

For a shorter reproduction run, `./census 8 501 > sample` emits 475 records with at most 66 labels in each. Its sorted SHA-256 digest is `c38f0f991801fa9182936179ec3d33f8d8c84f2c1ba8ada758bf1b11b02b4e81`. This sample matched the development executable used for the three full streams byte for byte. Run `python3 audit_stream.py sample` to validate the record structure, check the dimensions and count labels, and calculate the digest. The same script accepts several stream paths, such as `python3 audit_stream.py cases.0 cases.1 cases.2`, and checks that the shards have disjoint sets of dimensions.

## Recorded census

Each of the three production shards exited with status zero. The [census summaries](census-run.txt) and [sorted stream digests](audit17-run.txt) give the individual results. There were 364,890 boards entering the main arithmetic tests after the initial filters. Four expensive tests on groups of seven exceeded their local budgets and retained their branches. The census produced 264,081 records across 12,660 distinct board dimensions.

| Shard | Records | Distinct dimensions | Largest domain | Oversized records |
|---:|---:|---:|---:|---:|
| 0 | 84,503 | 4,208 | 144 | 1 |
| 1 | 90,874 | 4,207 | 142 | 1 |
| 2 | 88,704 | 4,245 | 77 | 0 |

The [refinement run](refine-run.txt) excluded both oversized records, on boards $850{,}500\times28{,}288$ and $357{,}000\times28{,}512$. This leaves **264,079 records** for the downstream solver. The counts here describe only the arithmetic stage.

## Line search and residual MILPs

Run the shared line program on the stream prepared above.

```sh
g++ -std=c++17 -O3 -march=native ../common/solver.cpp -o solver
./solver 17 --models < solver-input > models17.jsonl
```

The solver uses the [same label-support, thickness and line-cover arguments as at 16](../16/). Required labels are included in each profile test. It enumerates patterns with at most 11 labels by the [endpoint bound](../14/). See the [line log](line-run.txt) for the three partitions of the input.

| Shard | Input records | Supported domains | Both axes | Weighted | Boundary pairs | Open |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 84,502 | 77,787 | 8,847 | 11 | 1 | 0 |
| 1 | 90,873 | 83,502 | 8,380 | 11 | 0 | 0 |
| 2 | 88,704 | 81,542 | 9,013 | 9 | 0 | 0 |
| Total | 264,079 | 242,831 | 26,240 | 31 | 1 | 0 |

The only case reaching the final line-cover test was 765 × 720. A second implementation found three candidate boundary pairs in one direction and two in the other. They cannot be combined. The combined JSONL export of 31 distinct boards, in shard order, has SHA-256 `5d9c39a2ee5edf7aaa3e40cd480c35bb519752dda779e7477a4300561091aee2`. As at 16 the exported programs relax any remaining mandatory-prefix constraints.

The [boundary replay](../boundary/) checked 51,882 pairs and excluded all 31 boards with integer arithmetic. On 3,825 × 2,880 and 3,240 × 1,700 there were no admissible boundary pairs on either axis. The [29 nonempty compact MILPs](../boundary/off17.txt) were infeasible with optimizer presolve disabled.
