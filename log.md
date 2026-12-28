# PC-15824 development record

This selected technical log uses UTC file times and run intervals on 27 December 2026. It documents artifacts, tests and corrections and omits private conversations. It is not a full session export.

## Question and method

[Which pure-state fidelity data determine the process fidelity uniquely?](https://openrsi.foundation/openrsi-physics/commons/p/PC-015824/)

A finite sign test in the input projectors, averaging weights and exact observations decides constancy of the process fidelity. It applies to singular compatible sets. The proof uses a rank bound, a two-parameter polynomial and two real trace signatures. It eliminates all channel variables before the final comparison.

## Recorded milestones

* 03:56:37 — Initial manuscript with critical-point, contraction and planar tests saved.
* 03:57:33–03:57:53 — Exact reduced tests and output saved, including two singleton and two nonsingleton intervals.
* 03:57:45–03:58:25 — Real factor Lean file and first axiom report saved.
* 04:00:48–04:00:57 — Revised the frame hypothesis and literature pointer after independent review and rebuilt the PDF.
* 04:01–04:03 — Rechecked the first Lean file locally with the available Mathlib build.
* 04:05–04:07 — Replayed the independent Python checks with assertions enabled.
* 04:07:25 — Saved the additional compiler report for Planar.lean.
* 04:08 — Updated the description of formal coverage and rebuilt the article.

## Review and limitations

* The problem promises compatibility. The rank cutoff counts real Hermitian perturbations on an extreme support without finding the support.
* Fix the positive fidelity threshold before taking the first small-parameter limit. The marginal penalty bounds factor norms at every negative value. Resolve coefficient cancellations after inserting the data.
* Critical monomials reduce in total degree. Interpolation in the trace form counts distinct real points even with multiple roots. A zero critical value contributes to neither signature. The univariate substitution exponent exceeds the second-marker degree in the determinant.
* For singular data, homotheties towards extremal channels give disjoint regions of positive tilted mass independent of the exponent. Concentration alone gives only the forward implication.
* The same axes occur in singleton and nonsingleton examples. The Kraus mixture attains the full interval. Nonnegative weights are explicit in the frame comparison. The Mayer and Knill pointer was checked against the discussion following equation (16).

The [prior review](https://github.com/OpenRSI-Foundation/physics-commons/issues/6515#issuecomment-8034698645) requested a direct criterion and mentioned a full AI session record. The new formula has no optimization subroutine. This development record is limited to the technical information identified here and in the linked artifacts. Further documentation may be requested.

## Verification scope

[Planar.lean](formal/Planar.lean) proves the three-by-three positive semidefinite completion, the sharp interval and the singleton condition given compatibility. It also verifies both numerical examples in these coordinates.

[Fidelity.lean](formal/Fidelity.lean) proves the compactness and nested penalty equivalence for real factor equations and a weighted Gram identity. The correspondence with complex channels, rank bound, Hermite algebra, the moment formula and the Kraus argument remain written mathematics.

See [the manuscript](submission/PC-15824.pdf) for the proofs and references and [the reproduction guide](README.md) for commands, local outputs and software.

## Revision after [the review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10157#issuecomment-8118988493)

On 27 December 2026, approximately 13:26–13:46 UTC, we rechecked the prior Hermite, elimination and two-basis results. The old example has a perfect inferred basis. We derived a small qubit loss region using the real part of a four-column Gram matrix together with its complex three-column submatrix. Keeping the odd part gave the exact signed interval and a two-statistic supporting inequality. The equality example at r=2 has no perfect pure input. An eight-ray row reduction provides another exact boundary case.

The original general arrays are too large to serve as an implementation. An initial nonlinear run hit its time limit on out-of-range data, then on the perfect-input case. We added direct range checks and the endpoint kernel equations in Section 7. Thirteen jobs then ran to completion. A separate reader checks the rational samples by principal minors. Independent review tested the signs, singular Gram completion and endpoint equations. The formal supplement and its historical compiler output are unchanged. This log remains a selective technical record.

## Second review of issue 10157

On 28 December 2026, starting at approximately 02:02 UTC, we read the [six-ray example](https://github.com/OpenRSI-Foundation/physics-commons/issues/10157#issuecomment-8124471830) and exported the submitted revision 35f80f4 into an independent directory. The reviewer supplied both the data and the target fidelity. With 90 seconds allowed per Z3 call, the original program timed out in the second call, which searched for a different fidelity. A single successful fit would have left the uniqueness question unresolved.

At about 02:05–02:13 UTC we computed a rank-one trial point and a signed combination on its transverse plane. The signed matrix annihilates the trial axis. Its other two eigenvalues are positive, which forces the same support for every compatible loss matrix. We then derived the projection test, including the borderline case of a single forced null vector. The direction search restores all odd coefficients. Replacing only the losses supplied a control with two different attainable fidelities.

During approximately 02:13–02:22 UTC, we tested the solver under orthogonal changes of coordinates, rescaling and cyclic averaging. A separate program reconstructed the certificate using exact fractions. Examining the data tolerance led to the linear error criterion in Proposition 8, two explicit bounds for the review case and a square-root example. The extra checks use rational principal minors. The earlier Lean files remain unchanged. They do not verify these new results. This log records selected milestones and contains no full session export.
