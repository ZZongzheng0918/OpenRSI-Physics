# PC-5966 technical record

[Physics Commons PC-5966](https://openrsi.foundation/openrsi-physics/commons/p/PC-005966/) · 27 December 2026

This is a selected technical record of the AI-assisted work. Dates and times reflect local file events and work intervals in UTC. It omits private conversation and is not a complete session export.

## Result

A balanced spatial splitter and threshold detectors on just one port support a bounded estimator of ideal parity after photon loss, collisions and independent dark counts. The Fisher information of the entire click-count likelihood is quadratic in N on a stated operating interval under the resource and overlap assumptions of Theorem 1.

## Milestones

* 04:31–04:34 UTC — Checked the posing and multimode metrology sources. Derived the one-port occupancy recurrence, inverse dark map and slope test.
* 04:35:06–04:35:14 — Saved both final formal proofs.
* 04:37–04:39 — Extended the first numerical checks from single modes to actual Dicke pulses using four-group ordered-time integration. Evaluated the fixed detector countercheck.
* 04:39–04:42 — Tightened the delay and jitter estimates after independent review. Added the hardware comparison, fixed a typesetting error in the numerical header and rebuilt the article.

## Independent review and attempted counterexamples

1. Ignoring undetected trials can misstate the information. The count likelihood includes zero clicks and counts above the photon number. The direct Stirling enumeration independently checks the occupancy recursion and its parity expectation.
2. The proof needs a positive overlap floor. Orthogonal internal supports reduce the quantum information to N. We check matched, partly overlapping and disjoint Fock inputs separately from multimode Dicke exchange integrals.
3. Uniform end-to-end transmission includes insertion loss and collection. Total-variation tolerances assume a calibrated phase-independent error law. They do not follow from marginal efficiencies alone in the presence of correlated faults.
4. A fixed 64-channel example makes the finite-resource limitation explicit. The component report cited in the manuscript does not establish operation of the complete proposed interferometer. The working range and gate, delay, transmission, false-count and jitter tolerances are part of the theorem's implementation conditions.

## Clarification after the public verification report

* 13:33–13:37 UTC, 27 December 2026. Delimited the finite-size and asymptotic bounds. Added the small-size upper bound and tested 15 two-photon examples by exact rational arithmetic. Specified the start of the transmission budget, overlap assumptions and detector-kernel restrictions. Added a separate tensor-product estimate for calibrated passive optical deviations. Rebuilt the eight-page document and inspected the output. The two formal source files are unchanged.

## Scope and replay

The precision is local and per incident pulse pair. It requires a phase lock, mode control and end-to-end performance that improves with N. A fixed array with 75% transmission has markedly smaller information at N = 16. The hardware numbers describe design requirements and a component comparison. No experiment or unlimited scaling of current devices is claimed.

Fifteen Lean theorems cover the occupancy support, normalization and weight recursion, a bound on the weights, full and centered likelihood inequalities, finite spectral slope and information estimates. The optical model, dark inversion, pulse overlap, error budgets and numerical examples rely on the paper and computation.

[readout.py](checks/readout.py) tests exact conditional parity with a direct Stirling-number count and computes complete likelihoods for seven even N values and three overlaps. [dicke.py](checks/dicke.py) evaluates exact rational exchange integrals for the multimode pulse and differentiates the ideal number law before applying the same detector. The likelihoods use 72-digit decimal arithmetic. See [single-mode tests](records/readout.txt) and [Dicke tests](records/dicke.txt).

See [README](README.md) for commands and [the paper](submission/PC-5966.pdf) for the derivations and references.
