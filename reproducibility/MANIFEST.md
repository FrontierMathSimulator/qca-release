# Reproducibility manifest

The paths below are relative to the reproducibility directory. The commands assume the pinned Python environment. The runner sets each program's working directory to the folder containing it.

## Quaternion boundaries and spectral rigidity

- `quaternion/verify.py 9` enumerates the coefficient box through nine, residue vectors modulo four and paired identities. It checks 96,957 primitive sites, 32,768 residue vectors and 1,001 paired examples.
- `quaternion/frontier_checks.py` covers 99,348 primitive sites through dimension 36, dimension constructions through 5,000, and 41 prime-family cases. The two site enumerations overlap.
- `quaternion/test_frontier.py` compares 4,621 one-site decisions against convolution and eight moments on 6,498 sites. It checks finite-stage embeddings and minimality examples. `quaternion/calculator.py` provides the individual solver.
- `quaternion/test_cut.py` checks 4,096 normalized phase identities, 144 ordered multiplicity products and 720 dimension counts.

## Recurring cuts, rank five and cyclic indices

- `chains/verify.py` constructs the five-dimensional fusion matrices, checks products, Gram bounds, lifting and the two-site criterion on 3,120 vectors.
- `chains/check_cyclic.py` covers 26,878 order, twist and period combinations and 7,483,971 phase identities through order 12. The rectangular recurrence sample checks the order of products.
- `chains/indices.py` implements the two index formulas and comparison criteria.

## Index one, translation units and marked cuts

- `circuits/check_priority.py` checks 2,080 window comparisons for the pointed example and the four split orthogonal matrices.
- `circuits/verify_flow.py` compares 125 fusion coefficients, checks 8,256 excluded radii, and tests the two explicit product witnesses and the higher-rank examples.
- `circuits/verify_regroup.py` uses exact phases in 18,720 block identities, 21,760 composites, 1,360 suffix inverses and 1,600 two-block comparisons.
- `circuits/check_valuation.py` verifies the arithmetic for the marked-cut appendix and finite-window calculation, including 115,200 products with and without conjugation.

## Free kernel, finite-window index and membership

- `transport/check_free.py 10` tests 118,096 nonempty reduced words, plus 10,000 power thresholds.
- `transport/check_window.py` uses `circuits/verify_flow.py` and tests 24,320 products, 20,280 window checks and invalid inputs. `transport/alpha-radius-one.json` is the example matrix.
- `transport/membership.py` checks the marked-class algorithm including noncentral supports, nilpotent components and 1,215 modular tests. The input multiplication tables must come from a linking category.

## Rank-two Iwahori extraction

- `iwahori/reproduce.py` runs the tests under `iwahori/tests/` and rebuilds the five exact certificates from `iwahori/code/` for comparison with `iwahori/expected/`.
- The binary, ternary, single-scalar, multi-scalar and quadratic models use the finite bounds in the paper's reproducibility section. Symbolic arguments establish the all-depth statements.
