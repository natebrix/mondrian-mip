# Convex log-barrier topology search

This directory documents an experimental Operations Research attack on blind discovery and continuous relaxations for the equal-area distinct-width Mondrian problem, using the strictly convex log-barrier formulation of seam height balance.

None of the blind sweeps here produced a new perfect Mondrian tiling. Together, however, they establish a concrete structural obstruction for continuous relaxations, quantify why naive topology search over unweighted 3-connected graphs has no smooth funnel toward rationality, and demonstrate a weighted macro-topology harvesting mechanism that finds hundreds of exact rational partial skeletons per second.

## 1. Seam balance as a strictly convex optimization problem

Consider a planar rectangular dissection of the unit square with $k$ tiles of positive target areas $c_e > 0$ (normalized by $\sum_e c_e$, so $c_e = 1$ for equal-area tilings). Let $G_x = (V, E)$ be the horizontal seam bipolar $s$–$t$ DAG with boundary potentials $x_s = 0$ and $x_t = 1$, where each edge $e = (u, v)$ is oriented left to right ($x_u < x_v$). Define

$$
E_c(x) = -\sum_{e=(u,v)\in E} c_e \ln(x_v - x_u)
$$

on the open polytope $P = \{x \in \mathbb{R}^{|V|-2} : x_u < x_v \text{ for all } (u, v) \in E\}$.

For every interior seam $i$,

$$
\frac{\partial E_c}{\partial x_i}
= \sum_{(i,v)\in E} \frac{c_{iv}}{x_v - x_i} - \sum_{(u,i)\in E} \frac{c_{ui}}{x_i - x_u}.
$$

Since $c_e / (x_v - x_u)$ is proportional to tile height $h_e$, **$\nabla E_c(x) = 0$ is identically the seam height-balance system**. Because $-\ln(t)$ is strictly convex and diverges as $t \to 0^+$, every planar bipolar floorplan topology admits a **unique** real equal-area realization $x^* = \arg\min_{x \in P} E_c(x)$, computable to machine precision in a few damped Cholesky Newton steps.

## 2. The real-vs-rational obstruction ($k = 9$ over $\mathbb{R}$)

A central consequence of the convex barrier is that **strictly distinct-width equal-area rectangular dissections already exist over $\mathbb{R}$ well below $k = 24$**.

`barrier_probe.py` solves $E_1(x)$ on an explicit 6-vertex, 9-edge asymmetric planar bipolar DAG:

```text
edges = [(0,1), (0,2), (0,3), (1,2), (1,5), (2,3), (2,4), (3,4), (4,5)]
x*    = [0.0, 0.1899684728, 0.4381375116, 0.6879565495, 0.8712249622, 1.0]
```

The resulting 9 rectangles tile $[0, 1]^2$ with equal area $1/9$, disjoint interiors, seam alignment error $< 10^{-15}$, and pairwise distinct widths separated by at least $0.00165$. Anisotropic horizontal stretching makes the board and all 9 tiles nonsquare with 18 distinct side lengths. The sole obstruction is that $x^*$ is irrational.

**Consequence for continuous MILP/MINLP relaxations:** Any purely real-geometric relaxation (LP, SOCP, SDP, or spatial branch-and-bound on coordinates without number-theoretic cuts) is already strictly feasible for every $k \ge 9$. On the exact factorial integer grid $F = 23 \cdot 21! \approx 1.17 \times 10^{21}$ used in [complete.py](../complete.py), every irrational solution for $9 \le k \le 23$ sits within $10^{-21}$ of integer lattice points, leaving generic coordinate cutting planes with negligible dual leverage.

## 3. Experimental results

All experiments below use zero knowledge of $k = 24$ or the known solution, except the diagnostic neighbor probe in `barrier_probe.py` which measures the local rationality landscape around the benchmark seam graph.

| Experiment | Program | Scope | Throughput / Volume | Exact rational hits | Zero-duplicate perfect hits |
|---|---|---|---|---:|---:|
| Real $k=9$ & 1-edge landscape probe | `barrier_probe.py` | 189 1-edge neighbors of the 24-tile seam graph | 189 Newton solves | 0 / 189 (184 have 0/12 rational coords) | 0 |
| Pure unweighted 3-connected sweep | `barrier_sweep.cpp` | Blind Tutte growth from $K_4$, $k \in [24, 36]$, $d_{\text{core}} \le 2$ | 556,915 grown; 89,478 solves in 4.0 s | 0 (`max_partial_rat = 1`) | 0 |
| 1-parameter L-peeling (spanning allowed) | `lpeel.cpp --allow-spanning` | Words in $\{T,B,R,L\}^{k-4}$ + H/V close, $k \in [24, 42]$ | 398,109 words; 469,746 roots in 4.8 s | 33,658 (all have $\ge 2$ duplicates) | 0 |
| 1-parameter L-peeling (non-spanning) | `lpeel.cpp` | Same, forbidding spanning `R` on step 0, $k \in [24, 44]$ | 781,385 words; 585,499 roots (34,153 zero-dup over $\mathbb{R}$) in 6.7 s | 0 | 0 |
| Weighted macro-barrier (small graphs) | `harvest_macro.cpp --mode small` | $K_4$ ($M=5$), $W_4$ ($M=7$), Prism ($M=8$), $k \in [20, 34]$ | 43,484 barrier solves in 0.036 s | 150 distinct-unit-width rational macros | — |
| Weighted macro-barrier (general Tutte) | `harvest_macro.cpp --mode general` | Blind Tutte $M \in [10, 18]$, $d_{\text{core}} \le 2$, $k \in [24, 36]$, $r \le 14$ | 12,009 topologies; 5,215,994 solves in 8.4 s (~623k/s) | 6 distinct-unit-width rational macros | — |
| Rational-weight macro-barrier ($M \le 9$) | `harvest_rat_weights.cpp` | All 49 bipolar orientations of $K_4, W_4, \text{Prism}, W_5, \text{Prism}+\text{diag}$, $q \in [1, 4]$, $k \in [24, 26]$ | 31,684,104 solves in 28.5 s (~1.11M/s) | 9,608 rational macros (`LCM <= 500`) | — |
| Generalized corner-cancellation MILP | `solve_hole_mip.py` | Dual-orientation 5-nonzero MILP (`dx=11, dy=5`) on integer & rational-weight peeled holes | 4 general + 20 small integer holes; 300 cleanest rational peeled holes (`norm_lcm` 6–102, 600 MILPs in 185.7 s on 4 cores) | — | 0 |

Reference timings above were measured on 4 Intel Xeon (AVX2) cores with GCC 13 (`-O3 -std=c++17 -fopenmp`) and Python 3.12 / SciPy 1.18.1.

## 4. Key findings

1. **Flat rationality landscape under local topology moves.** In `barrier_probe.py`, perturbing even a single edge of the rational 24-tile seam graph shifts all 12 interior coordinates through $H(x^*)^{-1}$, collapsing 184 of 189 neighbors to zero rational coordinates (best simultaneous approximation error $\ge 1.15 \times 10^{-8}$ at denominator $\le 10^4$, matching Dirichlet's random-irrational floor). Local metaheuristics minimizing `distance(x*, Q)` over unweighted 3-connected graphs therefore lack a smooth funnel.
2. **Low zero-forcing dimension alone does not yield rational roots.** Even when restricting to 3-connected planar topologies with greedy zero-forcing dimension $d_{\text{core}} \le 2$ (`barrier_sweep.cpp`) or 1-parameter non-spanning L-peeling words (`lpeel.cpp`), generic topologies have high enough algebraic degree that none of 89,478 unweighted barrier solves or 585,499 non-spanning 1D roots landed on rationals. Allowing a spanning `R` move decouples the two arms into linear equations (producing 33,658 exact rationals), but decoupled rectangular arms always force leaf width collisions.
3. **Weighted and rational-weight macro-topologies break the irrationality wall, but fixing an outer skeleton still hits Diophantine rigidity.** Solving $E_c(x)$ with integer room weights $c_e \ge 1$ on small 3-connected macro-topologies ($K_4$, $W_4$, triangular prism, and $M \in [10, 18]$) harvests exact rational partial floorplans at high speed (`150` in 36 ms for $M \le 8$; `6` from 5.2M solves for $M \in [10, 18]$).
   - Relaxing individual hole-room areas from integers to **rational weights** $c_e = w_e / q$ summing to an integer hole area $r$ (`harvest_rat_weights.cpp`) dramatically expands the rational yield: across all 49 verified bipolar orientations of $M \le 9$ graphs with $q \le 4$ and $k \in [24, 26]$, 31.68 million barrier solves harvest **9,608** exact rational macro-floorplans (`LCM <= 500`), peeling into **33,375** unique rectilinear holes modulo reflection.
   - Nevertheless, running 600 dual-orientation signed-corner cancellation MILPs (`solve_hole_mip.py`) across the 300 cleanest holes (`norm_lcm` 6–102, 3,400–12,200 valid Farey placements each) produced 0 completions. Committing to a rigid outer macro-skeleton first fixes boundary coordinates tightly enough that matching an $r$-tile distinct-width interior tiling remains rare—whereas ranking discrete tile areas directly by divisor richness $\tau(A)$ and solving the balanced seam-configuration MILP globally ([blind_search.py](../blind_search.py)) blindly recovers the 24-piece solution without prior parameter tuning.

## 5. Reproduce

Standard-library diagnostic probe (no external dependencies):

```sh
python3 -I barrier/barrier_probe.py
```

Compile and run the C++17 OpenMP sweeps (from this directory):

```sh
g++ -O3 -std=c++17 -fopenmp barrier_sweep.cpp -o barrier_sweep
g++ -O3 -std=c++17 -fopenmp lpeel.cpp -o lpeel
g++ -O3 -std=c++17 -fopenmp harvest_macro.cpp -o harvest_macro
g++ -O3 -std=c++17 -fopenmp harvest_rat_weights.cpp -o harvest_rat_weights

./barrier_sweep --threads 4 --trials 150000
./lpeel --threads 4 --trials 300000
./lpeel --threads 4 --trials 150000 --allow-spanning --max-k 42
```

Harvest rational weighted macro-floorplans and solve their connected holes with SciPy/HiGHS (requires the root [requirements.txt](../requirements.txt)):

```sh
./harvest_macro --mode general --threads 4 --trials 3500 --min-k 24 --max-k 36 \
  | python3 solve_hole_mip.py

./harvest_macro --mode small --threads 4 --min-k 24 --max-k 34 \
  | python3 solve_hole_mip.py --peel --min-r 8 --max-r 13 --limit 25

./harvest_rat_weights --q-max 4 --min-k 24 --max-k 26 --max-lcm 500 --threads 4 \
  | python3 solve_hole_mip.py --peel --two-arms --min-r 8 --max-r 13 \
      --max-raw-lcm 300 --max-norm-lcm 200 --seconds 0.8 --workers 4 --limit 300
```

## Scope and trust boundary

All numerical Newton solves and continued-fraction snaps in this directory are heuristic discovery filters only. Every reported exact rational macro-floorplan is verified in exact 128-bit integer fraction arithmetic (`Frac`), and any candidate complete tiling returned by `solve_hole_mip.py` is checked by exact `Fraction` area, disjointness, coverage, and strict noncongruence checks (`verify_and_scale`). Nothing in this directory is used for the lower-bound proofs in [lines/](../lines/), [certificate/](../certificate/), or [proof/](../proof/).
