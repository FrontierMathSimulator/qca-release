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

## Completeness and arithmetic of the joint kernel

- `circuits/check_support.py` checks oblique support, a nonzero Jordan component, the eight normalized quaternion-group units and three asymmetric cyclic examples.
- `circuits/check_kernel.py` checks the cocycle, the commutator obstruction, primitive sites in eight grades, a shear and two-grade localization.
- `circuits/check_forms.py` enumerates alternating three-forms through dimension six over the binary field and dimension five over the ternary field, checks constructions through dimension 32 and verifies scalar coboundaries.

## Spread growth and ancillary dimension

- `transport/check_height.py` checks the reflection commutator on a coordinate vector and tests kernel stabilization on all 60,710 two-by-two matrices over the residue rings of moduli 1 through 12.
- `transport/check_spread.py` checks 4,416 three-grade cases through exponent 100.
- `transport/check_resource.py` compares 72,000 matrix index cases, 35,000 denominator profiles and 900 spectator cases. The padding matrices are arithmetic controls and need not be fusion matrices.
- `transport/check_padding.py` tests period rounding, oblique support, the gap-one obstruction, 20,000 cut budgets, 3,375 spectator powers and the odd-characteristic phase convention.

## Stable classification and finite resolution

- `circuits/check_stable.py` verifies charge-complete classes for up to three Fibonacci layers, the representation ring and the grading of the symmetric group on three letters, and cyclic groups through order seven. It enumerates exchange legs with coefficients below nine and lists the braided autoequivalences for nine abelian groups.
- `circuits/check_resolution.py` compares Fibonacci classes through length forty, computes decay factors, evaluates the parity chain for block sizes two through five, checks all fifteen one-site Pauli operators of the five-qubit code and constructs 300 reservoir conversions. Block sizes three through five use sampled basis vectors.

## Chiral translation and local probes

- `circuits/check_chiral.py` verifies the three-layer factorization, the one-site error and the charge flow for ranges through twelve, the wave packet displacement, and the error of an interacting three-site operator for ranges through 4,096. It tests the charge transfer bound on random interacting circuits. It does not test the lower bound on the range.
- `circuits/check_hidden_flow.py` builds a model with two blocks of five qubits and tests the data-site bound on 60 product states, the projection inequalities and the telescoped bound through four steps. It evaluates the address sums through width twenty and the guessing probability in a classical chain. It does not test the limit of large tables or layouts in two or more dimensions.

## Local determination and entropy conditions

- `circuits/check_local_determination.py` applies one correction step to weakly entangled states of twelve qubits, tests the support projection on ten qubits, bounds the residual at a corner star of a 17-qubit toric code patch with a coherent control state, and applies two correction steps to an automaton on five qubits. It does not test tails, the iteration for states or entangling circuits in two or more dimensions.
- `circuits/check_entropy_gap.py` tests the summation of entropies on 20 pairs of seven-qubit states and the reflection inequality for a vacuum of six qubits. For the deformed toric code it compares region entropies on a patch of 24 qubits with Ising entropies, checks 180 cases of the screening bound and computes the entropy condition for five arcs at three tensions. It evaluates the same condition for toric codes, the X-cube model, the code of Haah and bent cluster chains. It does not test the bound on the gap.

## Chiral phases

- `circuits/check_chiral_phases.py` verifies the commutation rules of the gauge-invariant generators and, on 15 regions, that they span the commutant of the plaquette operators. It applies one cleaning step to weakly entangled states of ten qubits with two solutions of the constraints, and compares the parities of concentric disks for fermions with Chern number one and for a trivial band. It does not test the iteration, the average over the gauge group, the decoupling of gauged states for general operators or the cancellation of the inverse.
