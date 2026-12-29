# What the ninth-order determinant and two negative zeros reveal

This is a partial result for [PC-91294](https://openrsi.foundation/openrsi-physics/commons/p/PC-091294/). The [proposal by Xinglang Zhang and Zhiqing Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/11318) establishes the determinant model and the sufficiency of the unordered variance pair. The results below use the same support, normalization and evenness hypotheses. They concern exact data. Analytic continuation here is not a stable prescription for noisy measurements.

## Results

1. Across any two compatible unordered pairs, the discrepancy in either ordered variance is at most $1/208$. Only the Taylor coefficients of the rate through degree eight are needed for this bound.
2. The complete scan is injective within the class in which the two channels have the same standardized fourth moment, even if its value is unknown and the spectral shapes differ. More generally a common unknown multiple of a fixed nondecreasing fourth-moment profile suffices. This includes arbitrary unknown common shapes at different scales and allows infinite support.
3. With no model restriction on competitors, two real zeros of the continued determinant provide individual variance brackets with attained single-channel endpoints. In particular, if **one** channel is concentrated at zero, or is the symmetric pair at the band edges, the other can be completely arbitrary and the unordered pair is identifiable.

## 1. Measurable invariants

Let $v=\int x^2\,d\mu$, $w=\int x^4\,d\mu$, $e=w-v^2$ for one channel. Then $0\le e\le v(1-v)\le1/4$. Use $S=v_1+v_2$, $p=v_1v_2$, $d=|v_1-v_2|$. Write $K(t)=\int\cos(tx)\,d\mu(x)$. The recorded curve gives the entire function
$$
 P(h)=\frac{1}{1-\int_0^h R(t)\,dt}=D_1(h)D_2(h),
\qquad D(h)=\det(I+h K_h),
$$
first for small positive $h$, then by continuation. Here $K_h$ on the unit interval has kernel $K(h(u-v))$. See [proposal §§2–3](https://github.com/DelicateNorman/dead-time-spectrum-pair/blob/4f92c063215b8b2f6ddc10fa30c1de5d82b12442/proof.md) for the Gaussian empty-interval calculation and convergence. The coefficient of degree $j$ is denoted $P_j$, without a factorial.

A single determinant through degree nine has the form
$$
 D(h)=1+h+\frac{v}{12}h^4-\frac{w+3v^2}{360}h^6+
 c_8 h^8+\frac{ve}{8640}h^9+O(h^{10}).
$$
Indeed the second Fredholm term is $h^2\int_0^1(1-t)(1-K(ht)^2)dt$. Term $m$ starts at degree $m^2$ by the Gram expansion of the exponentials: the first possible nonzero alternating determinant uses distinct powers $0,\ldots,m-1$. At $m=3$ the leading coefficient is the product of the moment determinants of orders $0,1,2$ for uniform time and for frequency, divided by $(0!1!2!)^2$. This follows by expanding and integrating the two squared Vandermondes, each of which contributes $3!$ times its moment determinant, cancelling the two Fredholm and Gram factorials. The moment determinants are $1/2160$ and $v(w-v^2)$. This proves the expansion.

Multiplication now gives three observables
$$
 S=12P_4,\qquad B=-360P_6=w_1+w_2+3(v_1^2+v_2^2),\qquad
 T=8640(P_9-P_8)=v_1e_1+v_2e_2-60p.
\tag{1}
$$
The subtraction cancels both unknown eighth-order coefficients. The term $-60p$ comes from the product of the two fourth-order terms.

## 2. Unrestricted finite-data bound

Sort variances in decreasing order, so $v_1-v_2=d$. Since $e_1+e_2=B-4S^2+8p$, (1) implies
$$
 T-\tfrac S2(B-4S^2)=(4S-60)p+\tfrac d2(e_1-e_2).
$$
For another compatible pair, denoted with primes, $(60-4S)|p-p'|\le(d+d')/8$. If $d+d'>0$, use $|p-p'|=(d+d')|d-d'|/4$. Thus
$$
 |d-d'|\le\frac1{2(60-4S)}\le\frac1{104},
 \qquad |v_i-v'_i|\le\frac1{208}.
$$
If both differences vanish the conclusion is immediate. This is a bound on the diameter of the admissible set. It leaves open whether that diameter goes to zero as all orders are imposed.

## 3. Identification under a common profile

Fix a nonnegative nondecreasing function $g$ on $[0,1]$ positive on $(0,1]$. Suppose each candidate pair has $w_i=c g(v_i)$, where $c$ is common to its two channels but can be different for competing pairs. The case $S=0$ is trivial. At feasible $p$ put $v_\pm=(S\pm\sqrt{S^2-4p})/2$ and
$$
 W(p)=B-3S^2+6p,\qquad
 m(p)=\frac{v_+g(v_+)+v_-g(v_-)}{g(v_+)+g(v_-)}.
$$
Here $W=w_1+w_2\ge0$. The difference $m-S/2$ equals half the variance gap times $(g(v_+)-g(v_-))/(g(v_+)+g(v_-))$. Both factors are nonnegative and nonincreasing in $p$, even if $g$ is discontinuous. Now
$$
 T=W(p)m(p)-S^3+(3S-60)p .
$$
At two feasible values $p_2>p_1$, $W_2m_2-W_1m_1\le6(p_2-p_1)$ since $m_2\le1$ and $W_1\ge0$. The right side is strictly decreasing, with drop at least $48(p_2-p_1)$. Thus $p$ is unique. Taking $g(v)=v^2$ proves the standardized fourth-moment result, including a zero-width channel with $w=0$. A common shape scaled by arbitrary factors about the origin meets this condition. There is no assumption that the common shape is known to the observer.

For clarity, the implication from identified variances to the complete pair uses the first-difference result in [proposal §§4–6](https://github.com/DelicateNorman/dead-time-spectrum-pair/blob/4f92c063215b8b2f6ddc10fa30c1de5d82b12442/proof.md). Briefly, near zero compare the half-sums and half-differences $A,B_*$ of the two log kernels. If the half-differences neither agree nor are negatives, let $p_*,q_*$ be the leading degrees of their difference and sum. The two-cycle and three-cycle terms in the log determinant at the first discrepant degree force
$$
 \int_0^1(d_{p_*}d_{q_*}-2d_{p_*+q_*})\,dx=0,\quad d_j=1+x^j+(1-x)^j.
$$
The bracket vanishes at $(2,2)$ and strictly decreases when either even degree increases, for $0<x<1$. The exceptional case requires unequal squared variance gaps. With equal gaps the only possibility is identical log kernels up to exchange. If either sum or difference vanishes identically, the two-cycle term alone fixes the half-sum. Compact support then identifies both spectra.

## 4. Two individually assigned zeros

Let $r_*$ solve $r+\sin r=2$ in $(1,6/5)$. For $0<r\le r_*$ define the operator $L_r=rK_r$. Its eigenvalues are nonnegative with sum $r$, and $D(-r)=\det(I-L_r)$ by evenness. For these lengths every kernel entry is strictly positive. Its top eigenvalue is simple and has a strictly positive eigenfunction. Indeed absolute values improve any sign-changing maximizer of the Rayleigh quotient, and the integral equation then gives strict positivity. Simplicity follows by orthogonality.

On the centered interval of length $r$ the operator dominates the cosine kernel $\cos(u-v)$ pointwise, hence its top eigenvalue is at least $(r+\sin r)/2$ by testing against $\cos u$. Its other eigenvalues have sum at most $(r-\sin r)/2<1$. Strict increase of its top eigenvalue follows by extending the top eigenfunction by zero to a larger interval: equality would contradict strict positivity of a maximizing eigenfunction there. It crosses one at a unique $r_\mu\in[1,r_*]$. The crossing is simple. In the fixed unit-interval representation the top derivative at a crossing is positive: write $L_r$ equivalently as the frequency Gram operator on $L^2(\mu)$ for the centered time window, using the map with kernel $e^{itx}$. Its derivative is half the sum of the two endpoint rank-one projectors. Their expectation in the top frequency eigenvector is strictly positive because the corresponding continuous time eigenfunction is positive at both endpoints. Differentiation at a simple isolated eigenvalue follows by differentiating its normalized eigenvector equation, or by the two Rayleigh inequalities and continuity of the isolated eigenspace. Thus the scan determines exactly two roots $-r_\mu$ in $[-r_*,-1]$ counted with multiplicity, one per channel.

For $0<|u|\le r_*$ the function $z\mapsto\cos(u\sqrt z)$ on $[0,1]$ is strictly decreasing and strictly convex. The sign of its second derivative follows from $\sin y-y\cos y>0$ for $0<y\le r_*$. Jensen's inequality and the secant bound give
$$
 \cos(\sqrt v\,u)\le K(u)\le 1-v+v\cos u.
$$
These comparison kernels are the spectra concentrated at $\pm\sqrt v$ and at $\{0,\pm1\}$ respectively. Let $r_-(v)$ and $r_+(v)$ be their first crossing lengths, in the displayed order. Both are continuous strictly increasing from $1$ to $r_*$. Comparison with the positive eigenfunctions gives
$$
 r_-(v)\ge r_\mu\ge r_+(v),\qquad
 r_-^{-1}(r_\mu)\le v\le r_+^{-1}(r_\mu).
$$
Each bound is attained for a single channel. Equality requires the corresponding extremal spectrum by strict convexity. For $r_-$ the equation is $(r+\sin(r\sqrt v)/\sqrt v)/2=1$ with its continuous limit. For $r_+$ the even block is the Gram matrix of $\sqrt{1-v}$ and $\sqrt v\cos t$ on $[-r/2,r/2]$. Its trace is $(1-v)r+v(r+\sin r)/2$ and determinant $v(1-v)[r(r+\sin r)/2-4\sin^2(r/2)]$. The odd block is below one. Thus the brackets require only scalar equations.

If a zero occurs at either endpoint, that channel is forced to have variance zero or one. Equation (1) then gives the other variance with no assumption on the other spectrum, proving the endpoint identification claim.

## What remains

Finite derivatives cannot by themselves prove unrestricted uniqueness, as shown in the proposal. The common-profile theorem compares pairs obeying the same profile, and the zero tests do not in general identify a variance exactly. Neither rules out all competing pairs of arbitrary even measures in the interior.
