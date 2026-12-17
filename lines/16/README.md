# Excluding 16 pieces on primitive rectangular boards

Assume the [exclusions through 15](../15/). A smallest tiling has no spanning tile. The [primitive-board reduction](../README.md) therefore applies. The computation below uses integer necessary conditions for a mixed-integer model of line patterns, strip thicknesses and boundary choices. It uses neither the 24-piece layout nor an enumeration of full seam graphs.

## Reproduce

Run from this directory with Python 3.10+ and GCC with libstdc++ on Linux.

```sh
python ../replay.py --k 16 --export /tmp/mondrian
python verify_seven.py
python verify_five.py
g++ -std=c++17 -O3 verify16.cpp -o verify16
./verify16
```

The replay compiles the census and solver in a temporary directory. It checks an independent count of the primitive board domain, the return codes of all processes, the sorted SHA-256 and length of each branch stream, and the combined output. It runs a second integer checker on every residual model and a separate positive test on the known construction. Add `--mip` to run the [compact boundary MILPs](../boundary/). SciPy is needed only for that option.

The two stages can also be run separately. A solver invocation checks only the data it reads. Use the replay for a coverage check. The plain commands below produce the same six residual cases in a different order.

```sh
g++ -std=c++17 -O3 -march=native census.cpp -o census
g++ -std=c++17 -O3 -march=native ../common/solver.cpp -o solver
./census > branches.txt
./solver 16 --models < branches.txt > models16.jsonl
```

## What was checked

| Stage | Count | Unit |
|---|---:|---|
| Primitive dimension pairs up to transposition | 523,830 | boards |
| Sufficient labels after prime-13 and count filters | 139,670 | boards |
| At least one branch exported | 9,362 | boards |
| Mandatory groups and remaining labels | 209,441 | branches |
| Individual label support | 150,973 | branches |
| Patterns on both axes | 8,015 | branches |
| Conditional thickness bounds | 6 | branches on six boards |
| Opposite boundary transitions on both axes | 1 | branch |
| Full line-cover search | 0 | branches |

Each of the three shards enumerates the same ordered list of board candidates. Shard `i` processes exactly indices congruent to `i` modulo three, starting at zero. The rows below concern the corresponding groups of branches. Distinct branches can share a board or even the same label set. The quoted totals include duplicates.

| Shard | Branches | After label support | Both axes | Thickness | Boundaries | Open |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 69,323 | 49,831 | 2,873 | 4 | 1 | 0 |
| 1 | 68,747 | 49,534 | 2,270 | 2 | 0 | 0 |
| 2 | 71,371 | 51,608 | 2,872 | 0 | 0 | 0 |

## Why the census covers every tiling

For each prime, the [gap inequalities](../README.md) enumerate admissible pairs of board exponents and multiplicity vectors for the tile exponents. The numbers of pairs for primes 2, 3, 5, 7, 11 and 13 multiply to 1,047,600. Exactly 60 combinations are fixed by transposition, giving (1,047,600 + 60)/2 boards. The product of the maximal prime powers in the board area is 10,461,394,944,000. The dimensions, tile areas and short sums fit in signed 64-bit integers. Empty profiles are dropped before assigning exponent bins.

Write W, H for the board spans, A for its tile area and x, y for a candidate tile's dimensions. Each label has x dividing A, y = A/x, x < W and y < H. Equal-area tiles with distinct widths have distinct heights too. The following rules apply whenever the indicated prime divides W. Interchange the axes when it divides H.

* **13.** Exactly three widths are multiples of 13. Use the [three-edge argument at 14](../14/) with 13 in place of 11. For two of the three, y is congruent to H modulo 13. For the third it is congruent to either H or −H. The corresponding signed sum of widths must be W. The first pass keeps the union of eligible triples. The second fixes an entire triple.
* **11.** Exactly five widths are multiples of 11. The [consecutive slab argument](rare-five.md) gives 20 sorted residue lists and 27 systems of signed linear equations. Each admissible five-label set is a possible mandatory group. The generator and a separate finite check of its coverage are included.
* **7.** The gap inequalities leave only the cases in [SEVEN.md](SEVEN.md). Seven unit widths obey one of five signed identities among their heights. The other possible group size is fourteen, which forces a pair of exceptional widths adding to W. If 49 divides W, also require the two widths divisible by 49 to add to W. When both spans are divisible by seven, require a seven-unit group on each axis.

For each group, all its labels are required and all other labels in its domain excluded. The census tests every compatible combination. With mandatory set F and available set L, a profile must meet the lower and upper counts in each bin induced by F and L. If no compatible profile has slack in a bin, all its nonmandatory labels are removed. Repeat these necessary tests until the pool stabilizes. A budget on the seven-unit lookup disables that cut when exceeded. This fallback was never needed here. The largest exported pool contained 70 labels.

## From branches to line models

The stream contains `W H n r` followed by n distinct candidate widths. The first r are mandatory. The [shared solver](../common/solver.cpp) repeats the count checks with each individual label forced. The supported pools give necessary pair compatibility. It enumerates all compatible subsets summing to the board span, of size at most floor((2k−1)/3) by the [endpoint argument](../14/). Suffix totals, gcd and subset-sum bitsets prune this enumeration. The bitset covers remaining targets up to 65,535. Larger sums still go through exhaustive search.

The [integer projection](../15/projection.md) uses the line-thickness equations and considers every first change from both opposite edges. The only branch to pass both directions had W = H = 720. A primitive square must be allowed because independent axis scaling can turn it into a strict rectangle. The [exact cover recursion](../common/dfs.hpp) tries disjoint outer lines on both axes, requires every chosen row to meet every chosen column once, and branches on any label still uncovered in one direction. If both covered sets agree at fewer than 16 labels, a genuine solution supplies another row containing a new label. The recursion strictly increases the covered sets and rejects this last board.

The [second checker](../boundary/) found one viable opposite pair on each axis of the 720 square. These two pairs cannot occur together. Five of the six boards had infeasible compact MILPs. The other board, 672 × 180, had no admissible horizontal boundary pair. Its vertical relaxation alone was feasible. See [the board-by-board results](../boundary/off16.txt). The export omits explicit mandatory-label bounds, a safe relaxation for this check.

## Integrity checks

The supplied replay order gives SHA-256 `ee359e9a569ac0cd8689bceee8acb81c8815ac71cd37d2543d350548bf7e5ef6` for the six models. The [replay script](../replay.py) records all three branch hashes. The graph check in `verify_five.py` is an extra audit of the five-label table. It contracts the connected eleven-unit component, leaving at most four vertices, since the remaining six edges including the boundary marker must give degree at least three. A cut of one or two edges is impossible by balance and distinct currents. Only the contracted vertex can have parallel incident edges. The checker enumerates terminal positions, residue potentials, orientations and tie orders. To test exact linear equations, it uses all 0–1 flows with the indicated unit supply and demand. Incidence with unit bounds is totally unimodular, so these flows span all admissible normalized real currents. Every permitted ordering has a matching system. This local check is independent of the slab derivation.
