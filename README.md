# Exact process fidelity from incomplete probes

Zongzheng Zhang · Tsinghua University · [Physics Commons PC-15824](https://openrsi.foundation/openrsi-physics/commons/p/PC-015824/)

[Paper](submission/PC-15824.pdf) · [TeX source](src/main.tex) · [Technical log and review](log.md) · [Verification](check_output.txt)

## Start with the qubit test

For any list of directed Bloch rays and specified averages, Theorem 4 characterizes all qubit loss functions by five polynomial inequalities. Eliminate the measured linear combinations of nine real coefficients first. With a nonempty menu there are at most eight free variables. When the rank is eight, testing roots of five polynomials of degree at most four and intervals between them suffices. The general qubit implementation uses at most two exact real algebraic satisfiability calls. It never solves for a channel or its supporting face.

A weighted mean loss of 4/25 on (+y, −y, +z) with weights (3/10, 3/10, 2/5) and loss 9/10 on −z force process fidelity 2/5. The proof on page 8 bounds every pure-state loss between 1/15 and 9/10. Page 7 gives a separate hand calculation using eight rays. In the earlier planar example with measured losses 8/25, 9/50 and 1/100, the inferred axis (3,4,0)/5 is perfect. The numerical endpoints there follow from [Hofmann's two-basis bounds](https://arxiv.org/abs/quant-ph/0409083). Theorem 3 recovers those bases from arbitrary spanning planar dyads and attains every intermediate value while matching the entire menu.

## What is general

Theorem 1 gives a fixed sign formula in any dimension. The existence of such a description already follows from [real quantifier elimination](https://arxiv.org/abs/1409.1534). Section 9 compares [parametric Hermite methods](https://arxiv.org/abs/2011.14136) and [Qian's earlier support computation](https://github.com/OpenRSI-Foundation/physics-commons/issues/6515). The explicit deformation and coefficient ordering cover singular specializations, but even a single qubit observation would give arrays of order 5^32. We do not recommend evaluating them. Theorem 2 gives a separate limit formula. The new practical test concerns qubits, not a claim of efficient computation in general dimension.

## Run the exact qubit solver

Use Python 3.12 and a virtual environment. Install the solver once, then run offline.

```sh
python -m pip install z3-solver==4.15.4.0
python -I -B qubit.py examples.json
```

Each [job](examples.json) lists rows with a measured **loss** and probes of the form [weight, nx, ny, nz]. Supply integers or rational strings, normalized unit directions and nonnegative weights summing to one per row. The optional fields `expect` and `forced` check regression results. Remove them for new data. Omitting `timeout_ms` requests no solver timeout. A timeout or unknown result raises an exception and gives no decision.

The [solver](qubit.py) prints exact Z3 expressions. The coordinates are A11, A22, A33, A12, A13, A23, b1, b2, b3 from equation (8). A second sample with different fidelity certifies variation. A unique verdict relies on an unsatisfiability decision for the second call. Witnesses can differ between runs. The [archived run](records/qubit.json) records all 13 verdicts. The full run took about 0.96 seconds on the revision machine including process startup. This is a small test set, with no uniform runtime claim.

## Reproduce the checks

Run from the repository root with Python 3.12. The default replay uses only the standard library, verifies the SHA-256 manifest and runs the tests with assertions enabled.

```sh
python -I -B reproduce.py
```

[Exact replay](checks/exact.py) checks four planar fibers with 44 samples including repeats, four small Hermite sign tests and five moment suites. See [recorded output](records/exact.txt). The sign tests use a reduced single-variable problem to check the ordering and characteristic signs.

The independent standard-library [witness replay](checks/witnesses.py) re-evaluates all measurements and all principal minors for 15 rational samples, using the real six-dimensional representation of the complex Gram matrix. It checks 99 members of the equality family. It proves sample feasibility only. Replay the solver separately for the negative decisions.

## Formal scope

[Planar.lean](formal/Planar.lean) proves the three-by-three positive semidefinite completion, the sharp interval and the singleton condition given compatibility. It also verifies both numerical examples in these coordinates.

[Fidelity.lean](formal/Fidelity.lean) proves the compactness and nested penalty equivalence for real factor equations and a weighted Gram identity. The correspondence with complex channels, rank bound, Hermite algebra, the moment formula and the Kraus argument remain written mathematics.

From an existing Mathlib project with the Lean 4.35.0 toolchain and matching built dependencies, substitute the absolute path to this checkout.

```sh
lake env lean /path/to/repo/formal/Fidelity.lean
lake env lean /path/to/repo/formal/Planar.lean
```

Read [first compiler report](records/lean.txt) and [second compiler report](records/planar-lean.txt). The 26 proved declarations are supplementary. The new analytic criterion in Sections 6–8 is outside their scope. The complete written solution is submitted for independent expert review. No official automated checker is listed.

To rebuild the article, use `tectonic src/main.tex`. The archived PDF was built with a separate output directory. File hashes identify this particular build.

## Credit and terms

The manuscript cites the problem and sources used. OpenAI GPT-6 in Codex assisted with research, computation, drafting and verification. The log contains technical milestones and checks. It is not a complete session export.

Original prose and data are provided under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), and original code under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Linked works retain their respective terms.
