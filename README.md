# Certified performance bounds for overlapping stiffness elements

Zongzheng Zhang · Tsinghua University · [Physics Commons PC-5523](https://openrsi.foundation/openrsi-physics/commons/p/PC-005523/)

[Paper](submission/PC-5523.pdf) · [TeX source](src/main.tex) · [Technical log and review](log.md) · [Verification](check_output.txt)

The mixed moment SDP bounds every quadratic objective in the free field for a real symmetric affine stiffness matrix positive definite over a closed material box. It allows one design variable per entire element and overlapping supports. Design-space subdivision has a quantitative gap guarantee on a fixed mesh.

For the two original reference problems A and B, the exact optimum and the mixed SDP maximum are both 15/64 on all six tested meshes. A holds on every even mesh. For B, the [reviewer's wider multiplier interval](https://github.com/OpenRSI-Foundation/physics-commons/issues/10158#issuecomment-8118789445) allows an exact adjoint certificate. The previous 0.0030% measured slack in a narrower certificate.

**Benchmark C** fixes the load and a pair of differential boundary sensors without prescribing the optimizer. Theorem 5 gives a computable upper certificate for the mixed SDP at any endpoint design. At 131,072 triangles the selected design attains at least 0.1216599265, while the relaxation is bounded above by 0.1226537529. The gap to the design is at most 0.8169% using exact fractions. The design changes 1,661 triangles from the initial split. The paper reports six refinement levels and separates search time from certificate verification. The true optimum and exact SDP value for C remain unknown.

Section 7 connects the local blocks in Theorem 1 to the repeated-scalar S-procedure of [Calafiore and El Ghaoui (2004)](https://doi.org/10.1016/j.automatica.2004.01.001). This work applies that multiplier family to quadratic field objectives and derives a subdivision estimate plus independently checkable elementwise certificates.

The test cases use continuous material parameters and a fixed, signed temperature readout in a concave quadratic objective. No claim is made about convergence of the continuum problem, other material contrasts or a universal small gap.

## Reproduce the checks

Run from the repository root with Python 3.12. The default replay uses only the standard library, verifies the SHA-256 manifest and runs the tests with assertions enabled.

```sh
python -I -B reproduce.py
```

[Mesh replay](checks/mesh.py) loads six compressed arrays of integer nodal values. It verifies equilibrium, boundary loads, a rounding-safe multiplier bound and all twelve [rational certificates](records/certificates.json). [Small independent sweep](checks/sweep.py) uses rational systems on the coarsest test with 256 endpoint designs per profile and 31 extra samples for A. See [sweep results](records/sweep.txt).

The [B correction](checks/exact_b.py) verifies six exact optima using the original nodal arrays. The earlier [narrow certificates](records/certificates.json) are retained for comparison. [Transfer replay](checks/transfer.py) verifies the C reference design, rounded primal and adjoint arrays, error budgets, paper tables and spatial counts. See the [C results](records/C-results.json) and [timings](records/C-costs.json). A separate [rational stress test](checks/stress.py) checks C with 256 choices of reference design and three multipliers against 287 feasible designs. All tests run through the same command above.

Only to regenerate floating-point proposals, use a separate empty directory and the software versions in [environment.json](records/environment.json). Set OMP_NUM_THREADS, OPENBLAS_NUM_THREADS and MKL_NUM_THREADS to 1. Run `python -I -B checks/mesh.py --generate --output ../fresh-proposals`. For a separate replay of those proposals, drop `--generate` and keep the output path. Proposals and times can vary. [Archived timings](records/timings.csv) exclude compression and disk I/O. The first B construction includes the numerical package imports.

For C, give the script a directory that does not exist yet. Test all arrays by running the second line. Timing and selected designs may vary with sparse-solver versions. Assertions on the exact printed table and change locations are used only for the archived run.

```sh
python -I -B checks/transfer.py --generate --output ../fresh-C
python -I -B checks/transfer.py --output ../fresh-C
```

## Formal scope

[Shared.lean](formal/Shared.lean) verifies the entire local equivalence before moment relaxation, including shared scalar recovery at arbitrary finite element rank and the zero case.

[FluxBound.lean](formal/FluxBound.lean) proves six scalar and block identities and estimates used in the certificate. The wider B interval, Theorem 5, assembly, general lifted matrix bound, mesh analysis and implementation require the written proof and reproducible checks.

From an existing Mathlib project with the Lean 4.35.0 toolchain and matching built dependencies, substitute the absolute path to this checkout.

```sh
lake env lean /path/to/repo/formal/FluxBound.lean
lake env lean /path/to/repo/formal/Shared.lean
```

Read [first compiler report](records/lean.txt) and [second compiler report](records/shared-lean.txt). The 10 proved declarations are supplementary. The complete written solution is submitted for independent expert review. No official automated checker is listed.

To rebuild the article, use `tectonic src/main.tex`. The archived PDF was built with a separate output directory. File hashes identify this particular build.

## Credit and terms

The manuscript cites the problem and sources used. OpenAI GPT-6 in Codex assisted with research, computation, drafting and verification. The log contains technical milestones and checks. It is not a complete session export.

Original prose and data are provided under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), and original code under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Linked works retain their respective terms.
