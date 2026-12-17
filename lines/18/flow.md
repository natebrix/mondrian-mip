# Ordering the strips with a network flow model

Fix a primitive board and all candidate row patterns. Tile $i$ has width $w_i$, depth $d_i$ and area $w_i d_i=A$. All row patterns are sets of distinct labels whose widths sum to $W$. Reverse the axes for the column test.

## Network formulation

A node contains the current depth $t$, active label set $P$, set $U$ of labels that have started, candidate pool $D$, and a deadline $e_i$ for each $i$ in $P$. The source chooses a first pattern at depth zero with $U=P$ and $e_i=d_i$. The next event is $s=\min_{i\in P}e_i$. If $s=H$, the node connects to the sink exactly when all $k$ labels have been used and the required labels and profiles pass.

Otherwise retain $C=\{i\in P:e_i>s\}$. A successor pattern must be $C\cup J$, with nonempty $J\subseteq D\setminus U$. For $j$ in $J$ set $e_j=s+d_j$ and require $e_j\le H$. Existing deadlines remain unchanged and $U$ grows by $J$. Remove unstarted labels too deep to fit, check compulsory labels and apply the count-profile restrictions. Each transition increases both depth and the number of used labels, so the network is acyclic.

Use one binary flow variable $f_a$ per arc. Require outflow minus inflow to equal 1 at the source, −1 at the sink, and zero elsewhere. The LP relaxation is integral by total unimodularity of the node–arc incidence matrix. Splitting labels, deadlines and admissible pools into states keeps the arc model a pure network. Additional side constraints outside those states would need separate analysis. The implementation evaluates reachability directly in this implicit graph, with no floating-point solve or explicit arc matrix.

## Why rejection is conclusive

An actual tiling gives a path by following its successive horizontal strips. Every interior pattern change is triggered by a tile ending. As the departing widths sum to a positive number and both patterns fill $W$, at least one new tile must start. A carried tile remains active continuously. A departed tile can never return.

If no tile carries through an interior change, a horizontal cut crosses no tile interior. Each nonempty side then has at least two tiles because a one-tile side spans the width. The minimum-size argument excludes both sides by the smaller-count results. This last pruning rule therefore relies on minimality and the no-spanning reduction.

The sweep permits any lateral order. Existence of a path gives a necessary condition only. In particular, separate row and column sweeps may choose different labels. If both pass, further checks are needed.

## Implementation invariants

* At a call to `visit`, all active deadlines are strictly after the current depth and at most $H$. This follows initially from the dimension tests and subsequently from the remaining-depth check. Thus a minimum deadline of $H$ means every active tile ends at $H$.
* The expression `(line & ~rest) == carry` checks the required intersection and rules out reappearance of past labels. Indexing on one carried tile with the fewest incident lines preserves every legal transition.
* The mutable deadline array needs no restoration after recursion. Descendants only assign labels outside their ancestors' used sets, and each future use of an inactive slot initializes it.
* Prime count restrictions remove impossible labels from a local pool. Restricting the per-board copy of the profile vectors leaves the cached unfiltered vectors intact.
* The suffix subset-sum table is used only for residual sums below its cutoff. Larger residuals remain eligible through the exact recursion.

## Independent tests

From this directory with GCC and Python 3.10 or later, run

```sh
g++ -O2 -std=c++17 sweep_probe.cpp -o sweep_probe
python3 sweep_oracle.py --mip < ../../examples/solution.csv
```

Omit `--mip` to run the exhaustive small tests without SciPy.

The probe runs the actual sweep with prime filters disabled to isolate its interval logic. The Python oracle chooses one start per used label and tries all integer start times on small inputs. An allowed pattern must occur in every unit strip, with at least one continuing label across each pair of consecutive strips. The optional independent time-indexed MILP uses a binary per possible tile start and a binary per strip and pattern. It equates label occupancy from these two descriptions and requires a continuing label at every interior coordinate. Both versions enforce the label count and forced labels.

The test set comprises 103 small interval instances, including simultaneous endings, required labels and disjoint slabs. Their pattern sets are antichains. They exercise interval logic and need not come from equal-area shapes. Four admit paths. The direct enumeration, time-indexed MILP and C++ sweep agree on every instance. The C++ probe also retains the actual line patterns of the 24-piece witness along both axes. These tests check the path routine separately from coverage of the board census or completeness of candidate-pattern generation.
