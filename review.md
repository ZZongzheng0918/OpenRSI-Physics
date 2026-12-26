# Review guide

The question is whether a fixed material and fixed alongshore wavenumber admit a loss of odd guidance as the half-width increases. A threshold equality does not count as a mode. The [manuscript](submission/proof.md) answers this question by Theorem 1 alone. No other theorem is needed to establish persistence.

## What to check

| Theorem | Locations | Decisive step and limits |
| --- | --- | --- |
| 1. Persistence | §§1–5, (1)–(15) | Work in the energy completion at threshold. The two leading derivative coefficients exceed 0.48 and the normalized remainder is less than 0.45. A first zero after a negative value would have the wrong derivative. |
| 2. Frequency | §6, (16)–(18) | Eliminating the exterior displacement at trial squared frequency $t$ contributes $\gamma t(1-t)$ times the exterior surface integral. This term is unchanged by the central variation. Both partial derivatives at an eigenpair are negative. Simplicity refers to the odd subspace. |
| 3. Onset | §7, (19)–(20) | The Robin condition belongs to the operator domain. The edge trace need only be in $H^{1/2}$. At threshold the exterior infimum may fail to be attained in ordinary $H^1$. The trace projection on $\sqrt2 e^{-z}$ is strictly positive, so the square-root term cannot cancel. |
| 4. Critical material | §8, (21)–(24) | Only a cut-off trial is extended by zero. To exclude a finite mode at the limiting critical detuning, first perturb a strictly negative finite minimum to slightly higher detuning. The transition depends on $p$ through a single-edge minimum. |
| 5. Wide strips | §9, (25)–(26) | The homogeneous Neumann lift is exponentially smaller than the pole. The normalization changes from two edges to one. A coarse exponential estimate precedes substitution of the limiting pole in the exponent. Uniformity as the pole approaches zero is not asserted. |
| 6. Soft plates | §10, (27)–(30) | The free slope trace is separated before expanding in mixed cosines. Different comparisons control each Gram diagonal and positive semidefinite order controls the cross term. Infinite scaled width is used only for positive scaled detuning. A limiting ratio of one alone does not decide existence. |

## Comparison with submission 9207

This comparison is restricted to the [pinned manuscript](https://github.com/QingyunQian/OpenProblemHunter/blob/3b7c6d4c1501613d0b021fcfde1fe5c2387e4773/problems/PC-90963-floating-strip-guided-wave/proof.md) linked in [issue 9207](https://github.com/OpenRSI-Foundation/physics-commons/issues/9207). We have not relied on its proof or on the outcome of its review.

- Theorem 1 reaches the same persistence conclusion. Both methods use the symmetry plane and a distinguished slowly decaying component. Qian uses rational lower approximations with a finite-dimensional indefinite inner product. The present proof works directly with the water field and scalar meromorphic transforms.
- The bound $H_2$ in our Theorem 4 is the universal ceiling in Qian's Theorem 2. Their lower bound on onset width is stronger than the exclusion through six used here. The odd mode count and the matched soft limit come from the [proposers](https://github.com/DelicateNorman/ice-strip/blob/2195ca46b6c7ba6ada233d38b46ed7774d8d4cfe/proof.md).
- The additional claims for review are the **strict frequency derivative**, the **quadratic gap including its coefficient**, the **fixed-material transition with strict bounds and dependence on stiffness**, the **two exponential limits including their leading constants**, and the **positive-detuning soft-plate transition**. These are distinct from the universal obstruction. This comparison makes no assertion of priority relative to the wider literature.

## Reproducible checks

Both exact finite-width scripts determine the signs at the two stated test points. The upper comparison at 8.183 is below one, while the lower comparison at 8.207 is above one. Their outputs concern the respective comparison scores. They are not point evaluations of the true nonlocal score.

The supplementary floating-point checks test intermediate formulas only. In the Robin test the continuum and discrete terms are evaluated independently of the resolvent integral. In the soft-limit test partial fractions evaluate the comparison sums at large finite stiffness reciprocal. The proofs of asymptotic equivalence are in the manuscript.
