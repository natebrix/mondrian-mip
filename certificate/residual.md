# Checking the residual line models

The C++ enumeration emits candidate boards and filtered lists of row and column patterns. The included reverse unit propagation (RUP) proofs certify infeasibility of a separate necessary model for each emitted board. They let readers check the last step using Python's standard library, without a MIP or SAT solver. Exhaustiveness of the board list and correctness of the earlier pattern filtering still depend on the mathematical reductions and the C++ code. The proof files cannot establish those facts on their own.

## Replay

From this directory with Bash, GCC and Python 3.10 or later, run

```sh
set -o pipefail
g++ -O3 -std=c++17 ../lines/line_bound.cpp -o ../lines/line_bound
../lines/line_bound --models | python3 -S residual_certificate.py residual.json
../lines/line_bound --thirteen --models | python3 -S residual13.py thirteen.json.gz
```

The first command checks the 19 residual boards at 12 tiles. The second checks 146 more at 13 tiles. Earlier counts have no residual boards. The proof checkers require every expected board, with a matching width and height in the supplied order. A failed command or nonzero exit invalidates a run. The scripts import `line_certificate.py` from their own directory, and `residual13.py` imports the shared model generator from `residual_certificate.py`.

| Tiles | Residual boards | 0–1 inequalities | RUP steps |
| ---: | ---: | ---: | ---: |
| 12 | 19 | 124,983 | 1,638 |
| 13 | 146 | 3,965,840 | 39,002 |

## What is checked

Each board supplies its dimensions, its candidate tile widths, and the retained lines as subsets of the width indices. With equal area, each width determines one height. The checker verifies the line sums and constructs the clausal model from [the independent certificate through ten](README.md). It orders the pairwise difference constraints by width, since the C++ export does not sort the labels.

Every actual tiling would satisfy these inequalities. In particular, every row and column of a tiling intersect in one common tile, and any pair of distinct widths requires a column containing only the wider of the two and a row containing only the taller of the two. The model omits cardinality, valuations and line multiplicities after filtering. Thus the RUP certificates apply even with those constraints omitted from the final integer program.

Each proof records a sequence of clauses concluding with a contradiction. The checker assumes each clause false in turn, then looks for a contradiction using only unit propagation on the model and previously accepted clauses. For 12 tiles the checker uses ordinary lists and sets. For 13 tiles a second implementation uses bitsets for speed. Two adjacent bits represent opposite literals. Binary clauses give implications and larger clauses use the remaining non-false bits to detect an empty clause or a forced literal. Both versions employ integer operations only.

## Optional regeneration

Generation uses `python-sat==1.9.dev27` in a separate Python environment. These commands verify newly generated proofs before writing them.

```sh
../lines/line_bound --models | python3 residual_certificate.py new12.json --make
../lines/line_bound --thirteen --models | python3 residual13.py new13.json.gz --make
```
