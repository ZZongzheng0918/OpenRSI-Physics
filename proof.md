# PC-91374 · Existence, independence of the silence threshold and a Fourier formula

Local research draft. The [problem](problem.json) is due to Huai-Ming Yu, [#13471](https://github.com/OpenRSI-Foundation/physics-commons/issues/13471). Yu's [#13709](https://github.com/OpenRSI-Foundation/physics-commons/issues/13709), [Theorem C](https://github.com/hmyuuu/OP/blob/dab4bc1ee33d34ffa984d5e5d7ebe18cc5ec0852/problems/op-0083-multiphase-drift-alarm-exponent/proof.md), proves coincidence of the two outer rates **after** the false-alarm allowance tends to zero, using an inner limsup. I use the same query model. The argument below addresses every fixed allowance in $(0,1)$, in particular the one in the question. It gives a variational value without limits. The evaluation of that value as $2/L_d$ for $d\ge3$ remains open.

## Theorem

Fix an integer $d\ge1$. Write $\varepsilon_p(N,\delta)$ for the minimax error with silence probability at the origin at least $p$, with $0<p<1$. Use either all allowed strategies or only parallel strategies, with ancillas allowed. Then for each $X>0$ the inner limit
$$
 e_p(X)=\lim_{N\to\infty}\varepsilon_p(N,X/N)
$$
exists and is positive. In both models the limit $\lim_{X\to\infty}-X^{-1}\log e_p(X)$ exists, is the same for all $p$ and equals
$$
 K_d=\sup_{T,a}\frac{-2}{T}\log\left(\sup_{\|x\|_\infty\ge1}|\phi(x)|\right),
 \qquad \phi(x)=\int_{\mathbb R^d}e^{i x\cdot\xi}a(\xi)\,d\xi. \tag{1}
$$
Here $\Delta=\{\xi_j\ge0,\ \sum_j\xi_j\le1\}$, $T>0$, and $a$ is a **real, possibly signed** smooth function compactly supported in the interior of $T\Delta$, with $\phi(0)=\|\phi\|_\infty=1$. We do not claim independence of $p$ for the inner limit itself. No exact unit silence requirement is imposed.

The class in (1) is nonempty by using any nonnegative smooth probability bump in the open simplex. Its transform has modulus strictly less than one at every nonzero point by strictness in the triangle inequality on an open set, and tends to zero at infinity. Each tail norm in (1) is positive by analyticity. The proof also gives $0<K_d\le1$. In particular the rate in the question equals Yu's $\kappa_d^*$, so the many-phase conclusion of his Theorem D transfers to the original fixed threshold.

## 1. Fixed product and the inner limit

Write $|t|_{\mathbb T}$ for distance to $2\pi\mathbb Z$, and use the maximum of these distances for a vector. A purified $n$-use strategy has a silent-branch vector
$$
 v(\theta)=\sum_{m\in n\Delta\cap\mathbb Z^d} v_m e^{i m\cdot\theta},\qquad
 P(\theta)=\|v(\theta)\|^2\le1 .
$$
Indeed defer measurements, retaining their outcomes in orthogonal registers. Each query increments a frequency by zero or one standard basis vector. Controls have no phase dependence. Apply the square root of the silent effect at the end. This argument also works for arbitrary ancillary dimension since only finitely many vector coefficients occur. A query on a branch that has stopped can use the reference arm. Along one coordinate the operator norm change of one query under a phase displacement $h$ is at most $|h|$. Telescoping the purified circuit gives $|P(\theta+h e_j)-P(\theta)|\le2n|h|$.

The even part of $P(t,0,\ldots,0)$ is a real polynomial in $\cos t$ of degree at most $n$. If the worst-case error is $\epsilon$ it is bounded by $\epsilon$ on $[-1,\cos\delta]$ in this variable. At $1$ the Chebyshev comparison gives
$$
 p\le\epsilon\,T_n\left(\frac{3-\cos\delta}{1+\cos\delta}\right)
 =\epsilon\cosh(2n\,\mathrm{arsinh}(\tan(\delta/2))) \qquad(0<\delta<\pi).
$$
For completeness, after rescaling the interval to $[-1,1]$, a polynomial bounded by one there that exceeds $T_n$ at a point to the right could be shrunk to agree there. Subtracting it from $T_n$ gives alternating strict signs at the $n+1$ extrema and an extra zero to the right, impossible. Thus $\liminf_N\varepsilon_p(N,X/N)\ge p/\cosh X$.

Fix $X$ and a base size $n$ with $X/n<\pi$. Take an $n$-use strategy for threshold $X/n$ with error $\epsilon$. For large $N$ put $q=\lfloor N/(n+d)\rfloor$. Simulate it at $q\theta$ by repeating each use $q$ times. For a parallel input, coherently encode each arm basis vector $|j\rangle$ as $|j\rangle^{\otimes q}$, then decode after the uses. In the symmetric occupation representation the same isometry sends $|m_0,\ldots,m_d\rangle$ to $|qm_0,\ldots,qm_d\rangle$, including the reference occupation. Its phase on each component is the original phase at $q\theta$. For each coordinate also require a separate test with silent amplitude
$$
 D_q(t)=q^{-1}\sum_{j=0}^{q-1}e^{ijt}.
$$
This uses $q-1$ photons in an equal superposition of the $q$ signal occupations, projecting back onto that superposition. Use the reference arm to pad the budget. Silence requires all tests to be silent. Origin silence is unchanged.

For a coordinate $|t|_{\mathbb T}\ge X/N$, if $q|t|_{\mathbb T}\le\pi$, the simulated strategy sees at least $qX/N$. Moving this coordinate to distance $X/n$ if necessary costs at most $2n(X/n-qX/N)$ in probability. If $q|t|_{\mathbb T}>\pi$ and $|qt|_{\mathbb T}\ge X/n$, the base guarantee applies. Otherwise
$$
 |D_q(t)|=\frac{|\sin(qt/2)|}{q|\sin(t/2)|}
 \le\frac{X}{2n},
$$
since $q|\sin(t/2)|\ge q|t|_{\mathbb T}/\pi>1$. Taking the infimum of base errors and the upper limit in $N$ yields
$$
 \limsup_N\varepsilon_p(N,X/N)\le
 \max\left\{\varepsilon_p(n,X/n)+\frac{2dX}{n+d},\ \frac{X^2}{4n^2}\right\}.
$$
Send $n$ along a subsequence realizing the lower limit. This proves the inner claim in both models.

## 2. From bounded signed amplitudes to parallel experiments

A finite amplitude $\sum_m b_m e^{im\cdot\theta}$ with occupation indices in $N\Delta$ can be implemented after dividing by $S=\sum_m|b_m|>0$. Prepare the normalized amplitudes $\sqrt{|b_m|/S}$ and project onto the normalized vector with the compensating phases, giving the required scalar product. The remaining photons in each term use the reference arm.

Here is the key analytic fact for continuous signed amplitudes. Suppose $a$ satisfies (1), $|\phi(x)|<1$ off zero, and the Hessian of $\log|\phi|$ at zero is negative definite. Then
$$
 \|a^{*k}\|_1\longrightarrow1. \tag{2}
$$
To prove it let $\beta=\int\xi a(\xi)\,d\xi$ and $\psi(x)=e^{-i\beta\cdot x}\phi(x)$. Since $a$ is real of integral one,
$$
 \log\psi(x)=-x^\top Cx/2+O(|x|^3)
$$
near zero with $C$ real positive definite. The first derivative is zero, and the second derivatives of this logarithm are real by conjugate symmetry. Thus $F_k(t)=\psi(t/\sqrt{k})^k$ converges to $e^{-t^\top Ct/2}$. This is the Fourier transform of the centered and rescaled signed density $k^{d/2}a^{*k}(k\beta+\sqrt{k}\,y)$.

We record the domination details to justify **total variation** convergence. On $|t|\le r\sqrt k$ for small fixed $r>0$ the modulus of $F_k$ is bounded by $e^{-c|t|^2}$ for some $c>0$. Outside this ball its integral is at most $k^{d/2}\rho^{k-1}\|\psi\|_1$ with $\rho=\sup_{|x|\ge r}|\psi(x)|<1$. The transformed functions converge in $L^1$, so their inverse transforms converge uniformly to a probability Gaussian. For each fixed order $h\ge1$ their derivatives of order $h$ have uniformly bounded $L^1$ norms. Indeed on the ball a typical differentiated term has $m$ differentiated factors with $1\le m\le h$, prefactor $O_h(k^{m-h/2})$, and at least $\ell=\max(0,2m-h)$ factors differentiated once. These factors are $O(|t|/\sqrt k)$ each. The other differentiated factors are bounded and the $k-m$ untouched factors supply $e^{-c|t|^2/2}$ for $k\ge2h$. Outside the ball use $\rho^{k-m-1}$, one undifferentiated Schwartz factor in $L^1$, and only polynomial losses in $k$. Finitely many small powers pose no problem. By integration by parts along a largest coordinate with $h>d$ the inverse transforms are dominated by $C_h/(1+|y|^h)$. Dominated convergence proves (2).

For an arbitrary $a$ in (1) multiply $\phi$ by the transform of a nonnegative smooth probability bump in the interior of $\eta\Delta$, for any $\eta>0$. This convolves the densities, increases $T$ by $\eta$ and cannot enlarge the tail norm $R$ in (1). The product has the required strict maximum and curvature because the bump has positive definite covariance. Call the new density $b$.

Fix $X$ and $k=\lfloor X/(T+\eta)\rfloor\ge1$. Put $h_N=X/N$ and $b_k=b^{*k}$. For each fixed $k$, sample $h_N^d b_k(h_N m)$ on $\mathbb Z^d$. Every nonzero coefficient is an allowed occupation by the support bound $k(T+\eta)\le X$. The coefficient norm tends to $\|b_k\|_1$ by Riemann sums. The unnormalized amplitude at $\theta=h_N x$ equals
$$
 \sum_{j\in\mathbb Z^d}\widehat b_k(x+2\pi j/h_N)
 =\widehat b(x)^k+o_N(1)
$$
uniformly on $\|x\|_\infty\le\pi/h_N$. Indeed the periodic sum has the stated sample coefficients by integrating its Fourier series over one period and using Fourier inversion. The nonzero translates are bounded using Schwartz decay and $\|x+2\pi j/h_N\|_\infty\ge\pi\|j\|_\infty/h_N$ there.

By (2), for all sufficiently large $k$, the limiting origin silence $\|b_k\|_1^{-2}$ exceeds $p$. The parallel implementation therefore works for all large $N$ at this fixed $X$. Its limiting worst error is at most $R^{2k}$ since $\|b_k\|_1\ge1$. Taking first the inner limit, then the lower limit as $X$ grows, then $\eta\downarrow0$, proves
$$
 \liminf_{X\to\infty}\frac{-\log e_p^{\rm parallel}(X)}X\ge K_d .
$$
In particular $K_d\le1$ by §1.

## 3. From any adaptive experiment back to signed amplitudes

Fix $X$ large and use nearly minimizing $n$-use adaptive experiments at $X/n$ with errors $\epsilon_n\to e_p^{\rm adaptive}(X)$. Project the silent-branch vector onto the unit vector $v(0)/\|v(0)\|$. The resulting scalar polynomial $f_n$ has modulus at most one, $f_n(0)\ge\sqrt p$, and modulus at most $\sqrt{\epsilon_n}$ in the drift region. Let $W$ be the Fourier transform of a nonnegative smooth probability bump compactly supported inside $\Delta$. Form
$$
 G_n(x)=f_n(Xx/n)\,W(\sqrt X\,x).
$$
It is the transform of a smooth, possibly complex density supported compactly inside $(X+\sqrt X)\Delta$. The bump makes $G_n$ decay at infinity. It attains its maximum modulus $M_n\ge\sqrt p$ at some $x_n$ satisfying $\|x_n\|_\infty\le C_p/\sqrt X$, where $C_p$ is fixed since $W$ decays. For $1\le\|x\|_\infty\le n\pi/X$ the bound is $\sqrt{\epsilon_n}$, and beyond this region the supremum tends to zero as $n\to\infty$ at fixed $X$.

Put $r_X=1+C_p/\sqrt X$ and $H_n(x)=G_n(x_n+r_X x)/G_n(x_n)$. Thus $H_n(0)=\|H_n\|_\infty=1$. If $\|x\|_\infty\ge1$ then $\|x_n+r_X x\|_\infty\ge1$. Take
$$
 \phi_n(x)=\tfrac12\left(H_n(x)+\overline{H_n(-x)}\right).
$$
This takes the real part of the **density** and preserves its support, the normalization and the upper bound on the tail. It is admissible for (1) with $T_X=r_X(X+\sqrt X)$. Consequently
$$
 K_d T_X\ \ge\ -2\log\left(\frac{\max(\sqrt{\epsilon_n},o_n(1))}{\sqrt p}\right).
$$
The quantity denoted $o_n(1)$ may be taken as the nonnegative remote tail bound for the bump. Taking $n\to\infty$ gives
$$
 -\log e_p^{\rm adaptive}(X)\le K_d T_X-\log p .
$$
As $T_X/X\to1$, the adaptive upper rate is at most $K_d$. The parallel lower rate from §2 and the inclusion of the two strategy classes complete the proof.

## Verification and scope

The argument is analytic. [check.py](check.py) tests finite identities, sign handling and negative controls in this argument. [Recorded output](results.txt) is supplementary. The code cannot certify the limiting analysis. This note does not establish the proposed trigonometric value or close the numerical gap at $d=3$.
