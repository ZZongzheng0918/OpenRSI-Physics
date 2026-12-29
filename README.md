# PC-091313 · A uniform theorem for short normalized periods

**Partial result.** Within the admissible positive-wave regime of the [official problem](problem.json), the cost satisfies $C[p]\ge1$ for $T=\int_0^P pL\,dx\le 10^{-3}$, with equality exactly for $p=1$ almost everywhere. Neither the number of layers nor the amplitude ratio is bounded in this statement. The result includes discontinuous patterns. For unrestricted periods the proof supplies sufficient tests only.

- [Proof and notation](domino_short.md). Sections 1–2 derive the identities and test, and Sections 3–5 control its error terms.
- [Exact rational checks](domino_check.py) and [output](domino_check.txt). Run `python -I -B domino_check.py` using the standard library. This checks scalar inequalities in the proof, not the differential equations.

## Research record, 29 December 2026 UTC

The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/12102) and its [supporting proof](https://github.com/DelicateNorman/domino-spacing-wave/blob/07f3b973be54220ad4c3fae64e2cb280067dd684/proof.md) supply the model, evolution identities and earlier perturbation results. I used these identities to eliminate the energy equation in a sufficient condition. The moving coordinate isolates the geometric oscillation without an error constant depending on the smallest layer. A weighted integral estimate controls both mean-square and uniform errors. The final expansion has positive slack after all error terms. The criterion need not decide profiles at larger periods. No numerical wave integration is used in the theorem.
