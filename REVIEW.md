# PC-4750 · Adversarial review and scope

The claim is a full answer to the posted **construction** problem under explicit assumptions on velocity fluxes and multiparticle correlations. Theorem 2 gives exactly monopole field dynamics for $f=\mathcal R_0m$. The higher reconstructed rows are passive. This claim concerns spatial cell moments in the resolved kinetic model and leaves the separate fluid assumptions in force. The statement asks for those assumptions and for agreement under them. A claim for arbitrary singular configurations and unrestricted instantaneous fluid statistics would be false. The two interpretations lead to different checks.

**A check on the word “passive”.** At fixed $f=\mathcal R_0m$, the higher reconstructed components can be transported without changing the field solution. Fixing $m_0$ alone would give a different test. Take a uniform spatial window on $[-h,h]$ and compare the densities $1$ and $1+\tfrac14\cos(kx)$ with $kh=2\pi$. Both raw zeroth moments equal one everywhere. The multiplier in Section 19 equals $-2$ on the cosine, so the reconstructed densities are $1$ and $1-\tfrac12\cos(kx)$. Both remain positive and they give different charge sources. This is a comparison of input arrays at one instant. The wavelength scales with the window, so the example gives no uniform accuracy claim as $h$ tends to zero.

## 1. Does the self-consistent field assume the conclusion?

A product of empirical measures includes diagonal terms. Simply replacing a distinct-particle sum by a product is unjustified. Even with a fixed smooth radial profile the second time derivative of the own-field pickup can equal −2/3 times acceleration times the squared profile norm. This effect persists as the averaging radius shrinks. Section 3 explicitly separates the common-field model from any derivation of factorization. Theorem 6 is a regularized stability result.

Sections 13–15 go further. For separated subluminal point charges the self retarded distance on a receiver tube is at most ε/(1−v*). Every distinct source is at least (d−ε)/(1+v*) away at emission. A plateau cutoff **only for force sampling** removes the self history exactly and leaves all distinct contributions and their derivatives unchanged. The physical Maxwell operator still has its original retarded kernel. This gives a common source-to-force rule without an unknown pair residual for this class.

Two initializations matter. Matched data on the common smooth interval agree with raw moments to third order in weak tests. The additional exact-raw point construction is proved on the first delay interval only. The constants depend on a fixed gap and regular histories. At separation 2h a line-window test gives h² times the quadratic pickup equal to 10/27, versus 1/4 exactly. The nonvanishing relative error 13/27 defeats a uniform close-pair claim.

## 2. Has the fluid problem been made cold by assumption?

The stream closure alone requires smooth velocity graphs. Narrow packets alone require a small third absolute moment and do not justify fixed arbitrary temperature. The pressure-bearing wave in Section 12 is an exact family with nonzero stress, but has special spatial dependence.

Sections 16–17 add a dynamically evolving finite-width family based on the relativistic waterbag reduction in [Besse, Section 2](https://www.oca.eu/images/LAGRANGE/pages_perso/nbesse/pub/NBesse_m3as12.pdf). A bag has a genuine interval of longitudinal momenta and a fixed canonical transverse momentum, with a transverse mechanical momentum varying with the wave. Its longitudinal stress is strictly positive. Twenty spatial moment fields per bag plus the shared potential and Maxwell fields give exact reconstructed continuity. The raw-data comparison uses no charge smoothing and no small-temperature limit. The geometry is planar and the bound is pre-overturning.

For arbitrary hot laws, one can use two opposite species of identical mass flowing together in each experiment. Every experiment has exactly zero net sources and zero retarded fields for all time. Initial moments in any prescribed finite velocity span can still be identical between experiments while a moment time derivative differs at order one. Section 18 gives the general argument. It concerns instantaneous closures with a fixed finite list of linear velocity statistics. It does not rule out kinetic descriptions, extra history, or special invariant families.

## 3. Does agreement mean equality of actual cell arrays?

In general a matched lift is a signed distribution and is distinct from a raw average. Theorems 2 and 4 provide matched solutions. Equations (11), (12) and (16) bound the differences with physical source reconstruction, flux truncation and raw averaging, respectively. Theorems on actual starting arrays state their own regularity and time intervals. A positive density can even give a negative reconstructed value on a cell-scale oscillation. The derivative bounds and the positivity assumption in fluid ratios cannot be dropped.

A fixed momentum ball or box can be inverted using additional offset moments and continuously overlapping centers. This is a derivative-sensitive operation. It does not solve a noisy discrete inverse problem. The option of a small joint phase-space cell has a different error parameter.

## 4. What was checked independently?

The proof was reviewed by separate AI agents, with no outside peer review implied. The following scripts use independently specified data and include negative controls.

| Script | Test | Scope |
|---|---|---|
| [algebra.py](checks/algebra.py) | Exact finite Taylor identities, mixed cutoffs and moment matching | Symbolic checks and selected modes |
| [source_test.py](checks/source_test.py) | Fourier Maxwell, charge continuity and deliberate sign errors | Fixed modes |
| [warm_wave.py](checks/warm_wave.py) | Relativistic thermal integration and nonlinear profile | One exact family |
| [adversarial.py](checks/adversarial.py) | Self pickup, close pair, loss of positivity, wrong factorization and velocity ambiguity | Counterexamples to extensions |
| [delay.py](checks/delay.py) | Implicit emission times and derivatives of retarded potentials | Prescribed moving sources |
| [waterbag.py](checks/waterbag.py) | Positive stress, boundary balances, mixed fluxes and Maxwell sources | 48 states and a smooth spatial section |

All numbers can be recomputed with the commands in the README. The scripts are checks of specific identities and examples. None is an official checker, a formalization of the entire proof, or a claim of a uniform dense point-particle limit.
