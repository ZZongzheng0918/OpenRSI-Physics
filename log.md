# PC-13209 technical record

[Physics Commons PC-13209](https://openrsi.foundation/openrsi-physics/commons/p/PC-013209/) · 27 December 2026

This is a selected technical record of the AI-assisted work. Dates and times reflect local file events and work intervals in UTC. It omits private conversation and is not a complete session export.

## Result

**Partial result.** Theorem 3 reduces a local factorization by two reflections with nonzero intervening flight to a search over two scalar constants. Each candidate must pass a differential test on the whole ray neighborhood. Theorem 5 constructs, for any given finite mirror germ, a smooth symplectic germ with the same derivatives of every order at the central ray and no finite realization on any neighborhood. This applies in particular to one plane reflection.

## Milestones

* 04:17–04:20 UTC — Compared the exact realization question with periscope and pseudogroup density results. Examined the distinction between a germ and an entire ray domain.
* 04:24:28 — Saved the final formal reflection identities.
* 04:27:47 — Added rational moving-ray checks against fixed planes.
* 04:28:39–04:29:09 — Revised the quantifiers and curvature test after independent review. Rebuilt the eight-page paper.

## Revision after [review of #10218](https://github.com/OpenRSI-Foundation/physics-commons/issues/10218#issuecomment-8118791361)

* 13:27–13:30 UTC — Read the review and checked the cited preprint's theorem, parameter count and finite-jet corollary against its TeX source. Revised the scope to a partial result. The first release did not cite this work. The revision attributes the count and analytic obstruction explicitly.
* Theorem 5 now states the smooth full-jet assertion for any finite mirror germ. The final step composes with that germ and uses the inverse word on restricted transverse patches. The positive-flight claim follows from impossibility even when signed flights are allowed.

**Relation to prior work.** [Zirun Nie, *The reflection complexity of symplectic jets*, v1.0, 10 December 2026](https://github.com/GhoulRabbit/optical-reflection-complexity/blob/0e0a5bdbccb5de8f1a58897619b121120e691c7d/paper.tex) already gives the parameter count (Lemma 4.1) and an analytic germ with no finite smooth realization (Theorem 1.1). Proposition 4 restates the count in rational ray coordinates. Nie treats matching a prescribed finite jet. The flat construction in Section 5 keeps a single realizable germ's full jet while forcing obstructions at nearby rays.

## Independent review and attempted counterexamples

1. Rank at every step follows by varying the perpendicular foot at fixed incoming direction. Orthogonality alone would not prove global embeddedness. The two-input condition and local inversion rule out a second sheet near any image point.
2. Include every rational point in the normalized grid, test pairs from all earlier boxes together and hold the integer bounds fixed over the hierarchy. Mere pointwise finite feasibility without uniform bounds is not the criterion.
3. A translation from parallel mirrors tests the case of equal initial and final directions. At zero intervening flight the projective reconstruction is inapplicable. A momentum shift on the cylinder tests the global period condition.
4. A rational jet-cost calculation and a construction with flat bumps disprove sufficiency of a test based solely on the Taylor series at the central ray. This is compatible with approximation results.

## Scope and replay

**What remains open.** For general lengths, Theorem 1 retains unknown impact points and directions. Theorem 2 retains infinitely many unknown integer bounds and gives no guarantee of finite termination. These equivalent feasibility formulations leave the general recognition problem open. The paper distinguishes signed flights, positive flights and additional visibility conditions for installed patches.

Sixteen Lean theorems verify vector identities, impact parameters, the invariant quadratic expression, the first variation and the last tangency implication for curves. The global embedding, compactness, transport, jet obstruction and smooth germ construction are written arguments.

[optics.py](checks/optics.py) verifies 313 rational transverse configurations in dimensions two to five, including signed flights and parallel or antiparallel endpoints. It differentiates impacts on two fixed planes independently and compares with the one-form equation. It also checks the jet arithmetic at twenty dimension and length combinations. See [the record](records/optics.txt).

See [README](README.md) for commands and [the paper](submission/PC-13209.pdf) for the derivations and references.
