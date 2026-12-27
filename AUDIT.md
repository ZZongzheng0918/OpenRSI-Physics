# What was checked

This is a self-audit and a record of independent AI-assisted review passes. Review by Physics Commons is requested. Page references refer to the [written proof](submission/auxiliary-baths.pdf).

## Scope

The accepted per-bath theorem [#237](https://github.com/OpenRSI-Foundation/physics-commons/issues/237) has the quantifier “for every allowed auxiliary bath” outside its finite time partition. Our condition has one finite matrix for each degree. A positive answer is a strict sign of one eigenvalue at some finite degree. The entries use aggregate moments and never require the per-bath partition. The absence of a speedup in the general criterion is a universal condition over degrees. A separate theorem gives a finite two-sided decision under explicit algebraic input assumptions. This is a **partial result** on [the clarification](https://github.com/OpenRSI-Foundation/physics-commons/issues/2062).

Theorem 2 rewrites Lemma 1 using [Lasserre, Theorem 3.2](https://arxiv.org/pdf/1009.0125#page=5). The compact theorem applies directly on compact images. The two-ball estimate handles bounded coordinate images that need not be closed. In Section 7 the denominator argument controls the full numerator space, so changes in the rank of a monomial basis cannot give a uniform finite degree cutoff.

Theorem 4 applies [Lafferriere, Pappas and Yovine, Corollary 3.10(2) and the following paragraph](https://www.georgejpappas.org/wp-content/uploads/2024/04/JSC01.pdf#page=20) to the two-stage deadline with algebraically given generators and polynomial spectral projections. A connected continuous family under these assumptions has constant spectrum. Variable rates remain outside this exact procedure.

| Test or argument | Main failure mode addressed | Coverage |
| --- | --- | --- |
| Common deadline, p. 2 | Forgetting the auxiliary duration, hitting at the switch, accepting equality | Both elapsed stages are charged. Strict contractivity converts an earlier hit into a strict deadline gain. |
| Boundary cases, pp. 2 and 6 | Zero tolerance, empty set, constant energy | Invertibility and the energy-order pairing rule out exact arrival from the wrong side. |
| Parameter measure, p. 2 | Action at an isolated temperature | Full relative support on the generator image. No continuity in temperature is used. |
| Simplex lift, p. 3 | Zero residuals, singular moment matrices | Positive slack permits interior weights. No matrix inverse is used. |
| Two-copy overlaps, p. 4 | Independent bath labels could cancel errors | Every square uses the same generator and duration on both replicas. The integrated block formula allows coincident rates. |
| Truncation, p. 4 | Unbounded rates, exchanging nonintegrable terms | Local mass survives a large enough cutoff. Positivity uses an explicit Poisson tail penalty. |
| Exact decision, p. 5 | Strict endpoints and repeated eigenvalues | Real closed fields, fixed finite rate palette, projectors with no spectral branch choices. |
| Variable rates, pp. 5–6 | The direct time gives equality at zero hold | The clipped quotient controls the derivative even if coordinates tie. It requires effective data and a nonzero margin for termination. |
| Three-state model, pp. 7–9 | Could the gap or spectrum alone settle the question? | Opposite decisions with the same spectrum, plus a negative answer exactly at threshold. |

## What is and is not formalized

1. **New proof.** [Localization.lean](formal/Localization.lean) proves a strict weighted quadratic lift for arbitrary finite residuals, a geometric separation result, localization on metric spaces of diameter at most one, and the resulting integral criterion with a single fixed positive simplex vector. Apply it on bounded generator and time coordinates with threshold twice the tolerance. The scaling in the paper converts the metric kernel powers into polynomials. [Compilation report](records/lean.txt).
2. **Earlier result.** [Solution.lean](submission/Solution.lean) reproduces Ruogu Li's scoped result exactly. The upstream Git blob is `db7429819b8a8fc3a1a32e4143f35559f3656159`. The [official verdict](check_output.txt) is exclusively for this file and the registered theorem. See [NOTICE](NOTICE.md).
3. The passage from physical inputs to the continuous residual family, the finite matrix statement, real quantifier elimination, and the sharpness results are written mathematics. They have no new official comparator verdict.

## Reproducible attempts to falsify the answer

- [Exact arithmetic](checks/exact.py) recomputes the direct residual and the earlier protocol, and checks the rational expressions for the integrated example at 20 inputs. Polynomial integration uses the full continuous rectangle. Its final comparisons use fractions. Decimal arithmetic proposes integer ceilings only.
- [Decision tests](checks/decision.py) use square-free factors and Sturm signs for the three-state class. They include a zero polynomial, roots at both boundaries, even contacts, odd crossings, and a threshold exactly at an algebraic endpoint. The program specializes Proposition 6. The general quantifier elimination algorithm is given mathematically.
- [Independent matrices](checks/overlaps.py) reconstruct generators and exponentiate them with SciPy, using 32-point Gauss–Legendre quadrature in each integration variable. All 24 one- or two-copy block computations agreed with time quadrature within 2e-12. The quadrature does not enter the proof.
- The article constructs analytic indistinguishable inputs for any terminating finite point-query method. A strict improvement can be missed by every queried bath, even when a finite number of derivatives is supplied. This difference in data access matters for interpreting the answer.
