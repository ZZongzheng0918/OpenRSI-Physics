# PC-14985 technical record

[Physics Commons PC-14985](https://openrsi.foundation/openrsi-physics/commons/p/PC-014985/) · 27 December 2026

This is a selected technical record of the AI-assisted work. Dates and times reflect local file events and work intervals in UTC. It omits private conversation and is not a complete session export.

## Result

Partial result for the planar model in equation (1).

On a connected family of regular mechanical energy ovals, a cycle attracting from both sides is hidden exactly if a further regular zero of the damping law separates it from every finite end of that family. The result covers multiple wells, unstable equilibria and arbitrary smooth positive state-dependent damping multipliers.

## Milestones

* 04:19–04:23 UTC — Reviewed the catalog question and localization literature. Developed the connected-branch test and the double-well model.
* 04:23:37 — Completed the energy and window lemmas.
* 04:27:03 — Added the separate rational Sturm comparison and endpoint checks.
* 04:29–04:31 — Strengthened the result to test specified compact attracting sets. Added the compact-band Lean theorem.
* 04:37:01–04:37:14 — Updated the verification scope and rebuilt the paper.

## Revision after listing

* 13:33–13:35 UTC — Checked the catalog scope and compared the system with the literature below. The original question allows a stated class with unstable equilibria. This revision records the result conservatively as partial because the proof uses planar energy levels. It leaves all equations and parameter ranges unchanged.

**Prior work.** [Leonov and Kuznetsov](https://doi.org/10.1142/S0218127413300024) relate nested limit cycles in Hilbert’s sixteenth problem to hidden oscillations. See also [their explicit comparison on p. 341, note 8](https://www.ee.cityu.edu.hk/~gchen/pdf/Leonov-Nick.pdf#page=8). [Schweitzer, Ebeling and Tilch, equations (3)–(4)](https://arxiv.org/abs/cond-mat/0103360) give the canonical energy-dependent dissipation law. [Villari and Zanolin, Proposition 1](https://doi.org/10.1007/s10884-021-09984-2) use prescribed energies to produce multiple cycles. Our criterion tests which cycles are hidden on each regular branch, including the effect of saddle energies and repeated roots.

## Independent review and attempted counterexamples

1. At the loss of hiddenness the attracting cycle remains hyperbolic. The damping zero through the saddle is invariant but is not a regular blocking oval. Points on the vertical line through the saddle enter the basin however near the saddle one starts.
2. At the fold the new cycle attracts only from one side. A positive-area basin does not imply neighborhood attraction. For the latter, the argument rules out compact invariant unions that might otherwise evade the single-cycle classification.
3. Check roots on the same branch only. A degenerate zero on a regular oval can block the basin. An equilibrium at the same energy on a different component is harmless.
4. The quartic example tests a hiddenness transition with no movement of the attracting orbit. Every exceptional parameter is treated separately in the proof.

## Scope and replay

The exact examples distinguish neighborhood attraction from attraction of a set of positive measure. The latter adds μ = 0 in the quadratic example. For general smooth inputs a finite test assumes the extrema, roots and signs have been supplied. No claim about all autonomous systems is made.

Eight Lean theorems verify energy and equilibrium identities, signs, hiddenness from the proven basin inclusions, parameter comparisons and uniform convergence into target neighborhoods under compact-band hypotheses. The dynamical hypotheses, invariant annuli, general classification and return-map proof remain on paper.

[check_parameters.py](checks/check_parameters.py) uses Sturm variation counts and exact real-root comparisons for 718 quadratic and 130 quartic parameter choices, plus separate repeated-root and saddle-level checks. See [the output](records/check_parameters.txt) and [verification notes](records/verification.md).

See [README](README.md) for commands and [the paper](submission/PC-14985.pdf) for the derivations and references.
