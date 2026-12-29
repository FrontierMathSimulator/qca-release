# Reproducibility

The collection supplies all project-specific calculation programs, test cases and fixed data. Use Python 3.11 or 3.12. From the repository root install the environment and run the reproduction command for your platform.

~~~powershell
py -3.11 -m venv .venv
.venv\Scripts\python -m pip install --require-hashes -r requirements.lock
.\scripts\reproduce.ps1
~~~

~~~bash
python3 -m venv .venv
.venv/bin/python -m pip install --require-hashes -r requirements.lock
bash scripts/reproduce.sh
~~~

Run a single computation group by appending `quaternion`, `chains`, `circuits`, `transport` or `iwahori`. Pass `--list` to display the programs and their arguments. The runner uses the same interpreter for each program and stops at the first failing process. The programs use Python integers, fractions and symbolic arithmetic. The programs for finite resolution, the chiral translation, local probes, local determination, entropy conditions and chiral phases also use floating-point arithmetic and random samples with fixed seeds. The regrouping sample uses a fixed seed and exact phase exponents.

## Examples

Run these commands from the repository root with the environment active.

~~~text
python -B reproducibility/quaternion/calculator.py 6 3 1 1 1 --index 3 --shortest
python -B reproducibility/chains/indices.py rank5 0 1 0 0 0 --compare 0 0 1 0 0
python -B reproducibility/chains/indices.py cyclic 0 1 1 0 1 1 0 1 1 --twist 3
python -B reproducibility/transport/check_window.py --matrix reproducibility/transport/alpha-radius-one.json --spread 1
~~~

The first command seeks a shortest shifted block in the quaternion chain. The next two evaluate the rank-five and cyclic formulas. The last extracts the integer index from an exact inclusion matrix. The supplied matrix gives H = 256 and an index of −1. The calculator assumes an actual local rule and a valid spread bound.

## Interpretation

Each manuscript supplies the mathematical argument and its hypotheses. Finite computations test the identities and examples described in the manifest. They do not establish infinite-chain statements. The Iwahori package compares five regenerated JSON certificates with fixed expectations under `iwahori/expected/`. Only generated copies go into `.scratch/`.

Original work is dedicated to the public domain under CC0 1.0 Universal.
