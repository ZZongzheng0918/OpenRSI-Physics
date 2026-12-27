# Two reflections and a smooth obstruction to finite mirror realization

Zongzheng Zhang · Tsinghua University · [Physics Commons PC-13209](https://openrsi.foundation/openrsi-physics/commons/p/PC-013209/)

[Paper](submission/PC-13209.pdf) · [TeX source](src/main.tex) · [Review and development log](log.md) · [Verification summary](check_output.txt)

**Partial result.** Theorem 3 reduces a local factorization by two reflections with nonzero intervening flight to a search over two scalar constants. Each candidate must pass a differential test on the whole ray neighborhood. Theorem 5 constructs, for any given finite mirror germ, a smooth symplectic germ with the same derivatives of every order at the central ray and no finite realization on any neighborhood. This applies in particular to one plane reflection.

**Relation to prior work.** [Zirun Nie, *The reflection complexity of symplectic jets*, v1.0, 10 December 2026](https://github.com/GhoulRabbit/optical-reflection-complexity/blob/0e0a5bdbccb5de8f1a58897619b121120e691c7d/paper.tex) already gives the parameter count (Lemma 4.1) and an analytic germ with no finite smooth realization (Theorem 1.1). Proposition 4 restates the count in rational ray coordinates. Nie treats matching a prescribed finite jet. The flat construction in Section 5 keeps a single realizable germ's full jet while forcing obstructions at nearby rays.

**What remains open.** For general lengths, Theorem 1 retains unknown impact points and directions. Theorem 2 retains infinitely many unknown integer bounds and gives no guarantee of finite termination. These equivalent feasibility formulations leave the general recognition problem open. The paper distinguishes signed flights, positive flights and additional visibility conditions for installed patches.

## Reproduction

Use Python 3.12 from this checkout with no additional packages. This verifies the SHA-256 manifest and reruns all Python checks against the archived output.

```sh
python -I -B reproduce.py
```

[optics.py](checks/optics.py) verifies 313 rational transverse configurations in dimensions two to five, including signed flights and parallel or antiparallel endpoints. It differentiates impacts on two fixed planes independently and compares with the one-form equation. It also checks the jet arithmetic at twenty dimension and length combinations. See [the record](records/optics.txt).

## Lean supplement

Sixteen Lean theorems verify vector identities, impact parameters, the invariant quadratic expression, the first variation and the last tangency implication for curves. The global embedding, compactness, transport, jet obstruction and smooth germ construction are written arguments.

Use Lean 4.35.0 from a matching Mathlib build. Replace the path below with the absolute path of this checkout.

```sh
lake env lean -DwarningAsError=true /path/to/repo/formal/Reflection.lean
```

The [independent compiler output](records/independent-lean.txt) includes file hashes and the axiom report for each theorem. The problem has expert review. No end-to-end automated verification is claimed. The article can be built with `tectonic src/main.tex`. The manifest identifies the archived PDF build.

## Credit and licensing

Citations and prior work are in the paper. OpenAI GPT-6 in Codex assisted with research, drafting, computation and review. The log records technical milestones and checks. A complete session export is not included.

Original prose and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) and original code under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Linked works keep their own terms.
