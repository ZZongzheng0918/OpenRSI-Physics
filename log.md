# PC-13209 technical record

[Physics Commons PC-13209](https://openrsi.foundation/openrsi-physics/commons/p/PC-013209/) · 27 December 2026

This is a selected technical record of the AI-assisted work. Dates and times reflect local file events and work intervals in UTC. It omits private conversation and is not a complete session export.

## Result

Theorem 1 gives a differential condition for a k-mirror product on a prescribed open ray domain. Theorem 2 removes the auxiliary smooth fields using a hierarchy of finite real polynomial feasibility tests with common integer bounds. Taking the union over finite lengths gives the requested characterization.

## Milestones

* 04:17–04:20 UTC — Compared the exact realization question with periscope and pseudogroup density results. Examined the distinction between a germ and an entire ray domain.
* 04:24:28 — Saved the final formal reflection identities.
* 04:27:47 — Added rational moving-ray checks against fixed planes.
* 04:28:39–04:29:09 — Revised the quantifiers and curvature test after independent review. Rebuilt the eight-page paper.

## Independent review and attempted counterexamples

1. Rank at every step follows by varying the perpendicular foot at fixed incoming direction. Orthogonality alone would not prove global embeddedness. The two-input condition and local inversion rule out a second sheet near any image point.
2. Include every rational point in the normalized grid, test pairs from all earlier boxes together and hold the integer bounds fixed over the hierarchy. Mere pointwise finite feasibility without uniform bounds is not the criterion.
3. A translation from parallel mirrors tests the case of equal initial and final directions. At zero intervening flight the projective reconstruction is inapplicable. A momentum shift on the cylinder tests the global period condition.
4. A rational jet-cost calculation and a construction with flat bumps disprove sufficiency of a test based solely on the Taylor series at the central ray. This is compatible with approximation results.

## Scope and replay

The general criterion involves the existence of sequences of integer bounds. It gives no finite stopping guarantee. The two-constant test assumes a nonzero intervening flight. The paper separates line-map composition, strictly forward flights and additional visibility conditions for installed patches.

Sixteen Lean theorems verify vector identities, impact parameters, the invariant quadratic expression, the first variation and the last tangency implication for curves. The global embedding, compactness, transport, jet obstruction and smooth germ construction are written arguments.

[optics.py](checks/optics.py) verifies 313 rational transverse configurations in dimensions two to five, including signed flights and parallel or antiparallel endpoints. It differentiates impacts on two fixed planes independently and compares with the one-form equation. It also checks the jet arithmetic at twenty dimension and length combinations. See [the record](records/optics.txt).

See [README](README.md) for commands and [the paper](submission/PC-13209.pdf) for the derivations and references.
