# Proof and certificate audit

## Scope of the answer

The [problem](problem.json) permits an exact variational characterization independent of bath size. The [answer](SOLUTION.md) is (4), with three integer and four real parameters and specified integrals. Its convergence theorem has an analytic proof. There is no machine checker for this problem. The optional numerical inequality uses two rational calculations. Neither finite heat samples nor the number of successful checks is an argument about the global infimum.

The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/12090) and [Zhang and Cui's note](https://github.com/DelicateNorman/two-gap-erasure/blob/80aab1cfa836b08a02a11ab8c29e885b3fd8df29/proof.md) give the earlier fluctuation and sorting framework and a prior lower bound. The latter number is not independently certified here or used in the theorem.

## Dependency map

| Obligation | Proof location | What a replay can check |
|---|---|---|
| Arbitrary joint unitary and any gap sequence | Main §2, (5)–(8) | Analytic. The reference law has the prescribed output marginal by unitarity. Coherences are allowed. A bounded-cost subsequence forces both populations to be macroscopic and the gaps bounded, without assuming separation or a positive lower bound on the second gap. |
| Conditional first moment at a rational direction | Main §3, (1), final calculation of §4 | [Bridge](bridge6.txt) compares the phase-corrected raw flux, an integrated Gaussian expression and the Fourier series. The derivation also covers diverging denominators. The tests use finite denominators. |
| Correct optimization for a lift with fixed mean | Main §3, (2)–(3) and [stationary transport §§1–2](transport5.md) | [Transport](transport5_check.txt) compares 5,994 permutations and integer windings with the increasing lift in four finite examples. Counting duplicate permutations is intentional. The continuous argument integrates two-cut crossing inequalities. |
| Feasibility and equality in (5) for fixed templates | [Rank §§1–3](periodic5_rank.md) | [Periodic checks](periodic5_check.txt) use exact binomials, strict and inclusive ranks and floating-point flux. The analytic upper and lower rank comparisons handle every sufficiently large size. Both the input and the reference tails enter the Taylor step. |
| Selection of one conditional plan even when atoms merge | [Flux §§1–3](periodic5_flux.md) and main §4 | Raw Gaussian comparison and Bézout shifts in the bridge. The real-center window in §4 averages an assembled atom and excludes mixtures of rank offsets. No sampling assumption on a microscopic tie is needed. |
| Irrational directions and arbitrary phase | [Stationary transport §§1–4](transport5.md) | Finite transport checks the exact change of anchor and the variance identity for discrete draws. Irrational ergodicity, disintegration and continuity of the cost are analytic. |
| Reduction of the irrational bound to the same infimum | [Density §§1–2](density5.md), main §5 | [Density](density5_check.txt) tests 90 rational parameter combinations, including a vanishing limiting second gap. The determinant and modular identities are exact. Approximation in parameter space is taken after the large-size result for each fixed template. |
| Strict upper bound on the variational value | [Upper estimate](upper5.md) | [Laurent polynomials](bound5.txt) and [real polynomials](independent6.txt) independently certify the same analytic estimate using fractions. Only the estimate is enclosed from both sides. |

## Three normalizations that affect the result

1. In the flux appendix the energy argument is $\sqrt A z$ and the phase is $s+H\lambda z$ modulo one, where $z$ is standard normal. Its scalar $\lambda$ is $\tau=x(lH/q-D)$ in §4. The local signed rank difference is $\Gamma=\mathcal F_{k,l}/g_{\sqrt A}(\sqrt A z)$. The conditional displacement mean is $\tau+\Gamma/f$. The displacement law has mass $f$ per unit length and mass $\ell f$ per period.
2. The arbitrary integer choice $qk+pl=j$ affects $\tau$ and $\Gamma$ separately. The substitution $(k,l)\mapsto(k-p,l+q)$ adds $xH$ to $\tau$ and subtracts $xH f$ from $\Gamma$ by (6) of the flux appendix. Thus both the mean and the quantile lift are unchanged. Formula (1) uses the positive Fourier character for the coefficient, and its reconstruction uses the negative character.
3. The triangular self cost in the transport lemma uses an unnormalized rank offset $Bz$, hence a displacement mean $Bz/f$ and probability argument shift $Bz/(\ell f)$. A constant shift $Bz$ in every fiber would give a different objective.

## How the bridge tests the formulas

[bridge6.py](bridge6.py) checks six templates at four phases and three standardized energies, including both signs of $H$, $p=0$, unequal fractions and a second gap larger than the first. Given $a=x/q$, the integral for $\Gamma$ in §4 has integrand
$$
 \frac{a}{1-e^{-a}}g_\sigma(V)
 \left[Bz-\tau+\frac{(l-\lambda B)V}{\sigma^2}\right] e^{-a\{s-HV\}}.
$$
On a cell $r<s-HV<r+1$, completing the square moves the normal mean to $aH\sigma^2$ and supplies the factor $\exp(-a(s-r)+(aH\sigma)^2/2)$. The probability and first moment between the two endpoints are evaluated using the normal distribution function and endpoint densities. This does not use the Fourier sum. For equal populations the original raw-coordinate integral is also evaluated with composite Simpson integration. The 72 Fourier comparisons, 72 Bézout changes and 48 raw-coordinate checks all require absolute errors below $2\cdot10^{-8}$.

[heat5_check.py](heat5_check.py) takes $p=3,q=4,j=1,\rho=1/2$, $H=\pm2$, $\eta=0$ or $1$. For $n=R^2$ the congruence $m_2=(R+4\eta)/H\equiv1\bmod4$ makes $H_n=H$. The integer energy labels $4R K+(3R+H)J$ have unit $x_n/(4R)$. These labels, multiplicities and rank splitting are exact. Gibbs weights, log probabilities and heat are floating point.

In the limit the circle has one atom for $\eta=0$ or two antipodal atoms for $\eta=1$. For even-wrap weight $w$, the jumps of the normalized quantile minus its linear part have magnitudes $1/2$ separated by $w$ in rank. Thus the squared magnitude of Fourier coefficient $m\ne0$ is $(1+\cos(2\pi mw))/(8\pi^2m^2)$. Averaging its shift over a Gaussian gives the exponentially damped cosine in the heat script. The single-atom case is $w=0$ or $1$. The bridge instead integrates overlap lengths of the rank intervals directly. The cost is affine between shifts where two interval endpoints meet, so only the zeroth and first Gaussian moments are needed per piece. All three average costs must agree within $2\cdot10^{-9}$. Merging the two atoms or reversing a nontrivial shift must fail the comparison by the margins in the script. Both tests use finite truncations for numerical diagnostics. Neither supplies a certified enclosure of a heat integral.

## Exact feasibility of the twelve finite examples

These particular diagnostics also admit a rational feasibility proof. The complement map on bit strings reflects bath energies about $E_*=\frac12\sum_i x_i$, so every input sent to system one has energy at least $E_*$, even if there is a tie at the median. The Gibbs probability of this event is bounded by
$$
 \Pr(E\ge E_*)\le \mathbb E e^{(E-E_*)/2}
      =\prod_i \frac{\cosh(x_i/4)}{\cosh(x_i/2)} .
$$
The checker uses $\log 2>2/3$ from the first term of the positive inverse-hyperbolic-tangent series. All twelve sets of gaps exceed $5/3$. Since $w/(2w^2-1)$ decreases for $w\ge1$ and $\cosh(x_i/4)\ge1+25/288$, each factor is less than $4/5$. The final comparison $4^n n^4<5^n$ is an integer test for every size in [independent6.py](independent6.py). This proves the required error bound at those sizes even when ordinary floating-point probabilities would underflow. The all-size achievability proof uses the separate rank lemma.

## Interpretation of the output

See the [finite table](heat5_check.txt). At the largest sizes in its three sequences, the scaled heats minus their respective template costs are about $0.04655$, $0.08785$ and $-0.10842$. They are not estimates of the error in the infimum or of a universal convergence rate. The displayed numerical upper bound concerns a separate sequence of templates in §5. See [the reproduction guide](README.md) and [research log](log.md).
