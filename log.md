# PC-5523 development record

This selected technical log uses UTC file times and run intervals on 27 December 2026. It documents artifacts, tests and corrections and omits private conversations. It is not a full session export.

## Question and method

[Practical semidefinite performance bounds for finite-element topology optimization with design-dependent stiffness](https://openrsi.foundation/openrsi-physics/commons/p/PC-005523/)

The mixed moment SDP bounds every quadratic objective in the free field for a real symmetric affine stiffness matrix positive definite over a closed material box. It allows one design variable per entire element and overlapping supports. Design-space subdivision has a quantitative gap guarantee on a fixed mesh.

## Recorded milestones

* 03:53:22–03:53:36 — Saved mesh code, integer proposals, rational bounds and timing records.
* 03:56:37 — Saved scalar and block Lean checks.
* 03:59:37 — Added an independent rational small-grid sweep.
* 04:01:11–04:02:32 — Revised the manuscript and rebuilt the PDF with both gap and cost tables.
* 04:01–04:03 — Rechecked the first Lean file locally with the available Mathlib build.
* 04:05–04:07 — Replayed the independent Python checks with assertions enabled.
* 04:07:04 — Saved the additional compiler report for Shared.lean.
* 04:08 — Updated the description of formal coverage and rebuilt the article.

## Review and limitations

* Testing perpendicular to the local field forces the whole flux vector to share one scalar. Zero field gives zero flux. After lifting we use only a necessary condition and do not extract a design from arbitrary moments.
* Corner testing in the general box can be expensive. The benchmark uses a direct path estimate. Compactness follows from the ball and element trace bounds. The quantitative subdivision argument holds on a fixed mesh.
* A primal maximization objective by itself cannot certify a ceiling. The smaller certificate holds for every feasible lifted point by the weighted sector inequalities and Cauchy–Schwarz, including the zero-energy case.
* Both source and readout stay fixed under design changes. Opposite halves have different sensitivities. The second profile does not track the material jump.
* The replay checks both boundary definitions and the removed pin convention. Radius rounding is outward and multiplier clipping is inward. Timings are separate measurements. The independent n=2 rational sweep tests endpoint and sampled designs. Sampling alone cannot certify the continuous box.

## Verification scope

[Shared.lean](formal/Shared.lean) verifies the entire local equivalence before moment relaxation, including shared scalar recovery at arbitrary finite element rank and the zero case.

[FluxBound.lean](formal/FluxBound.lean) proves six scalar and block identities and estimates used in the certificate. The assembly, general lifted matrix bound, mesh analysis and implementation require the written proof and reproducible checks.

See [the manuscript](submission/PC-5523.pdf) for the proofs and references and [the reproduction guide](README.md) for commands, local outputs and software.

## Revision following the review of issue #10158

* The [reviewer](https://github.com/OpenRSI-Foundation/physics-commons/issues/10158#issuecomment-8118789445) suggested the interval from I/2 to 9I/2 for B. The coefficient 3 in the sector inequality absorbs the resulting factor 3 exactly. The residual margin against the enlarged disk is crucial. An approximate adjoint alone would leave an error. The smallest margin lower bound across the six meshes exceeds 0.0284, while the gradient error upper bounds are below 0.000056.
* 13:27–13:31 UTC, 27 December 2026. Checked the earlier repeated-scalar scalings in Calafiore and El Ghaoui, derived a local certificate by completing two squares with the equilibrium identity, and tested candidate sensor profiles at n=32. The signed half-edge differential sensor was chosen after exploratory tests. We examined preliminary numerical results for several profiles. The optimization for the chosen sensor has no prescribed optimum.
* 13:31–13:33 UTC. Generated C proposals with three to seven sparse factorizations per mesh, then replayed the selected designs with integer residuals. The initial design loses to the search at every reported resolution. The [floating search log](records/C-costs.json) retains every explored objective, including decreases and near-ties. The [rational certificates](records/C-results.json) cover the chosen designs and the relaxation. A separate stress test compared 768 bounds against 287 designs on a two-by-two mesh.
* 13:34–13:38 UTC. Revised the paper, checked tables and the spatial distribution of changes, and rebuilt the article. The ten original Lean declarations are unchanged. No new global Lean claim is made.
