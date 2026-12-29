# PC-91313 · Optimal periodic spacing in the dense domino model

**Full solution for expert review.** We prove $C[p]\ge1$ for every admissible periodic profile, with equality precisely for $p=1$ almost everywhere. This result is specific to the dense-limit model in the [problem statement](problem.json).

- [Main proof and replay instructions](profile11_full.md) and [center certificate](domino10_center.md).
- [Center verifier](domino10_center.py), [initial net generator](profile11_net.py), [normalization identities](domino10_center_link.py) and [global verifier](profile11_check.js).
- [Independent integration and rounding checks](profile11_crosscheck.py). The [additional dynamics check](profile12_dynamics.py) reconstructs the two polynomials from the original evolution equations.

Run `python -I -B replay.py` in this directory with Python 3.12 and Node.js on PATH. All six checks use standard libraries. The [expected output](check_output.txt) comes from these local checks. The problem is designated for expert review and has no official checking program.

[Research log and corrections](log.md) · [Selected tool trajectory](trace/session.jsonl) · [Scope of the trace](trace/manifest.json)

The [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/12102) and [supporting note](https://github.com/DelicateNorman/domino-spacing-wave/blob/07f3b973be54220ad4c3fae64e2cb280067dd684/proof.md) by Xinglang Zhang and Zhiqing Cui supply the physical model, the basic evolution formulas for L and J, and the prior perturbative result. The full proof here treats the dense-limit comparison only.

## Research record for the global argument

The earlier two-moment relaxation admits configurations that fail a pointwise comparison. The material derivative of the stored past field in §2 supplies a positive quadratic term using the actual evolution. Adding the third moment constrains it further by the two comparison families. Numerical optimization guided the choice of storage coefficients. The proof fixes them as exact decimal rationals. We checked the center and the exterior using separate expansions, and linked the two polynomial pairs by exact substitution. The adaptive verification repeats all geometric decisions using integer arithmetic. No limiting choice of a mesh size is involved.

## Earlier partial results, superseded by the proof above

### A uniform theorem for short normalized periods

**Partial result.** Within the admissible positive-wave regime of the [official problem](problem.json), the cost satisfies $C[p]\ge1$ for $T=\int_0^P pL\,dx\le 10^{-3}$, with equality exactly for $p=1$ almost everywhere. Neither the number of layers nor the amplitude ratio is bounded in this statement. The result includes discontinuous patterns. For unrestricted periods the proof supplies sufficient tests only.

- [Proof and notation](domino_short.md). Sections 1–2 derive the identities and test, and Sections 3–5 control its error terms.
- [Exact rational checks](domino_check.py) and [output](domino_check.txt). Run `python -I -B domino_check.py` using the standard library. This checks scalar inequalities in the proof, not the differential equations.

## Research record, 29 December 2026 UTC

The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/12102) and its [supporting proof](https://github.com/DelicateNorman/domino-spacing-wave/blob/07f3b973be54220ad4c3fae64e2cb280067dd684/proof.md) supply the model, evolution identities and earlier perturbation results. I used these identities to eliminate the energy equation in a sufficient condition. The moving coordinate isolates the geometric oscillation without an error constant depending on the smallest layer. A weighted integral estimate controls both mean-square and uniform errors. The final expansion has positive slack after all error terms. The criterion need not decide profiles at larger periods. No numerical wave integration is used in the theorem.

## Uniform comparison near the equilibrium value of L

[A period-independent theorem](domino6_uniform.md) gives $C[p]\ge 1+\langle(L-1)^2\rangle/(250\langle L^2\rangle)$ for $\|L-1\|_\infty\le10^{-5}$. The period, layer count and contrast are unrestricted under this condition. Run `python -I -B domino6_check.py` to reproduce the [rational checks](domino6_check.txt). Large excursions at long periods remain unresolved.

[Global speed comparison](domino7_global.md) gives C > 0.9315 for all admissible profiles, with C > 1 outside the stated intermediate range of r. [The time variance criterion](domino8_variance.md) uses the positive cosine transform of an explicit kernel to narrow this range under a variance bound. The residual region remains open. Replay with python -I -B domino7_check.py and python -I -B domino8_check.py.

[Two geometric envelopes and weighted energy](domino9.md) prove C > 0.9953 for all profiles, and C > 1 when the physical mean of L lies outside (0.95, 1.0864) or its mean squared deviation from one is ≥ 89/750. The relaxed two-state obstruction explains why extra dynamical information is needed to reach 1. Run python -I -B domino9_check.py. The two fit scripts are optional exploratory searches.
