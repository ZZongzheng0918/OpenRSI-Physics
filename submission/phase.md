# Restoring phase information in the conformal estimate

A further comparison for PC-90962 by Zongzheng Zhang, Tsinghua University. This uses Appendix A of [the supplement](conformal.md).

**Proposition.** For any integer $n\ge3$ and any complex $b$ with $0<|b|\le 1/n^2$, the convex section
$$
 \Omega=\{(\zeta+b\zeta^n)/\sqrt{1+n|b|^2}:|\zeta|<1\}
$$
has strictly smaller flow amplitude than the disk for $0\le\omega\le49$. The conclusion is uniform over the full indicated ranges of amplitude, frequency and integer mode. The theorem does not treat arbitrary mixtures of modes.

The maps are injective since their derivatives have positive real part. They have area $\pi$ by integration. Convexity follows from positivity of $\operatorname{Re}(1+\zeta F''/F')$ for $|\zeta|<1$, since with $v=nb\zeta^{n-1}$ the expression is the real part of $(1+nv)/(1+v)$, positive for $|v|<1/n$. Equivalently, the tangent angle of the image of every interior concentric circle increases strictly with total increment $2\pi$. The images exhaust the section. The boundary is not circular, since a conformal map onto a disk with vanishing second derivative at zero must be affine by the disk automorphism formula.

## A general variational correction

Use the notation $D,w,H,\rho,W,V,X,Y$ of Appendix A. The following strengthens (C2) for any conformal map considered there. For every real zero-trace test function $\psi$,
$$
 \operatorname{Re}(e^{i\theta}[vHw])
 \le E(WH+\omega\rho\psi)-2[VH\psi]+[|\nabla\psi|^2].        \tag{P1}
$$
Indeed subtract the left side from the right side. Since $DX=WH+\omega\rho Y$ and $DY=VH-\omega\rho X$, the difference is
$$
 [|\nabla(Y-\psi)|^2]+E(\omega\rho(Y-\psi)) .
$$
Thus taking $\psi=0$ loses a nonnegative term. Keeping a nonzero imaginary component is useful even for perturbations of arbitrarily small amplitude. Estimate (P1) is an exact upper bound for every choice, so choosing a coefficient by a numerical heuristic does not assume that coefficient is optimal.

## Reduction to a cubic in the amplitude parameter

Rotate so that $b>0$. Write $m=n-1$, $t=|\zeta|^2$, $\alpha=\arg\zeta$, $\mu=n b^2/(1+n b^2)$, $c=\sqrt{n\mu(1-\mu)}$. Thus $0<\mu\le1/(1+n^3)$. Define
$$
 P=1-t,\quad M=nt^m-1,\quad Z=t^m P,\quad
 H=\mu M+2c t^{m/2}\cos(m\alpha).
$$
These formulas require no assumption that zero maximizes the conformal radius. Only the area normalization and the explicit map are used.

Choose $\psi=2c d\,t^{m/2}P\cos(m\alpha)$ for a real $d$, and set $e=\omega d$. Define
$$
 K_n(t^i,t^j)=\frac1{4(n+i)(n+j)(n+1+i+j)},\qquad
 K_n[f]=K_n(f,f)
$$
by bilinear extension. For $t^{(n-1)/2}f(t)\cos((n-1)\alpha)$, the energy $E$ equals $K_n[f]/2$ when $n>1$, or $K_1[f]$ when $n=1$. This follows by applying the inverse Laplacian to each monomial. For angular frequency $m$ the image of $t^{m/2+j}\cos(m\alpha)$ is $t^{m/2}(1-t^{j+1})\cos(m\alpha)/(4(j+1)(m+j+1))$. In particular $K_n[1]=1/(4n^2(n+1))$.

The three angular components of $WH+\omega\rho\psi$ have radial coefficients
$$
 \mu(MW+2n(1-\mu)e Z),\quad
 2c(W+e P(1+\mu M)),\quad 2c^2 eP,
$$
at frequencies $0,m,2m$ after factoring out $t$ to the corresponding half frequency. The gradient energy of $\psi$ is $2c^2d^2\cdot4/(n+1)$. Thus (C1) and (P1) yield
$$
 \frac{\operatorname{Re}(e^{i\theta}(Q_B-Q_\Omega))}{\pi\mu}\ \ge\ S_n(\mu)
$$
with
$$
 \begin{aligned}
 S_n(\mu)={}& L_n-\mu K_1[MW+2n(1-\mu)e Z]\\
 &-2n(1-\mu)\left(K_n[W+eP(1+\mu M)]+\frac{4d^2}{n+1}-2dJ_n\right)\\
 &-2n^2\mu(1-\mu)^2 e^2 K_{2n-1}[P],\\
 J_n={}&\int_0^1 t^{n-1}(1-t)V(t)\,dt.
 \end{aligned}                                               \tag{P2}
$$
Here $L_n$ is exactly the quantity in (C9). This is a polynomial of degree at most three in $\mu$.

For $n\ge7$ choose $d=0$. Since $|W|\le1$ and $\int_0^t|M|\,du\le t+t^n\le2t$, the radial integral formula $K_1[f]=\int_0^1(\int_0^t f)^2\,dt/(4t)$ gives $K_1[MW]\le1/2$. Therefore a sufficient expression for positivity in this case is
$$
 L_n-2nK_n[W]-\frac1{2(1+n^3)}.                              \tag{P3}
$$
For $n\ge64$ use $L_\infty-1/128-1/(2\cdot64^3)$, by the estimate of $L_n-L_\infty$ in Appendix A and $K_n[W]\le K_n[1]$.

## Interval check

The comparison up to $29/4$ follows already from Appendix A. If an equality occurs at a higher frequency, the energy identity and Cauchy--Schwarz give $\sin\theta_\Omega\ge\omega |Q_B|/\pi$. It suffices, by the same endpoint-direction argument as in (C8), to prove strict positivity at
$$
 \theta=\tfrac12(\theta_B+\arcsin(\omega |Q_B|/\pi)),\qquad
 \theta=\tfrac12(\theta_B+\pi/2) .
$$
These directions are fixed by the frequency and so are independent of $\mu$. The strict bounds would preclude equality, hence also reversal by continuity.

The verifier verify_modes.py [verify_modes.py](verify_modes.py) uses a slightly wider angle interval so the two test directions can stay fixed over a block $[a,b]$. The blocks have endpoints $29/4,8,9,\ldots,49$. Compute $\theta_*=\theta_B((a+b)/2)$ and $\epsilon=(b-a)/(2a)$. The two test angles are
$$
 (\theta_*-\epsilon+\arcsin B(\sqrt a))/2,\qquad
 (\theta_*+\epsilon+\pi/2)/2.
$$
Here $B(k)=k^2|Q_B(k^2)|/\pi$ as in §10, increasing in $k$. Also $|\theta_B'|\le1/\omega$ since $|Q'_B|\le\int|u_B|^2\le|Q_B|/\omega$ by spectral expansion. Thus the enlarged interval contains the required directions throughout the block. Its length is less than $\pi$, so strict projection bounds at both endpoints suffice. For $n=3$ set $-1000d$ to 20, 16 or 12 as the right endpoint is at most 31, between 31 (exclusive) and 39, or above 39. For $n=4,5,6$ use $-1000d=13,9,6$ respectively.

At each frequency node, evaluate (P2) at fractions $0,1/3,2/3,1$ of the full $\mu$ range, giving values $a_0,a_1,a_2,a_3$. Put $u=27a_1-8a_0-a_3$, $v=27a_2-a_0-8a_3$. The four coefficients in the degree three Bernstein basis are $a_0,(2u-v)/18,(2v-u)/18,a_3$. Positivity of all coefficients with a common margin gives the same margin on the full range. For (P3) and the infinite tail there is no free parameter left.

**Interpolation in frequency.** At fixed $\mu,\theta,d$, the absolute second derivative in $\omega$ of each tested expression is at most $1/2$. In fact the Dirichlet resolvent has sup norm at most $1/4$, by integrating the heat semigroup in absolute value and using disk torsion. Thus $v$ and its first two derivatives have sup bounds $1,1/4,1/8$ by its equation with constant boundary value. For $u_B$ they are $1/4,1/16,1/32$. This bounds the second derivative of $u_B(1+v)$ by $1/8$ and that of $L_n$ by $1/4$.

For the remaining terms use the positive kernel bound $|K_n(f,g)|\le K_n[1]\|f\|_\infty\|g\|_\infty$. For $3\le n\le6$, the first argument inside square brackets in (P2) has bounds $17,1.5,0.625$ for its value and two derivatives. The second has bounds $2.2,0.28,0.125$, since $|e|\le1$, $|d|\le0.02$, $|M|\le5$ and $\mu\le1/28$. Therefore the absolute contributions of the two squared norms to the second derivative are at most
$$
 \frac{1.5^2+17(0.625)}{112},\qquad
 \frac{2(0.28^2+2.2(0.125))}{24}.
$$
The $J_n$ term contributes at most $4n|d|/(8n(n+1))$ and the last term less than $0.001$. These bounds give the stated $1/2$, and the other modes are easier by (P3). For mesh $1/32$, the interpolation error is at most $1/16384$. This argument interpolates the actual expression at each fixed $\mu$. It needs no derivative bound on Bernstein coefficients.

**Series and rounding.** The verifier uses python-flint 0.9.0 at 112-bit midpoint precision with Arb error bounds. The functions $H_j$ of Appendix A are evaluated to degree 42 for the disk response and rotation. Since $\omega/4\le12.25$, the tail is bounded by
$$
 \frac{12.25^{43}}{(43!)^2(1-12.25/44^2)}<10^{-50}.
$$
The mode kernels use the same multiplication rules as Appendix A with degree 21. In the notation there, the numerator polynomial $P(t)$ differs from the exact numerator by at most $12.25^{22}/((22!)^2(1-12.25/23^2))<10^{-18}$. As $|\xi|\le1$, each of $W,V$ has error below $10^{-18}$. In the expression for $g$ each rotated series value has modulus at most one before truncation. The resulting error in $g$ is below $2\cdot10^{-18}$ since $\omega\ge29/4$. The bounds on the kernel arguments above and $K_n[1]\le1/8$ show errors below $10^{-14}$ per value of (P2), (P3) and the tail test, even using $2n\le126$ in (P3). The Bernstein conversion has maximum absolute row sum below 7. The program requires every lower bound to exceed $1/16384+10^{-10}$, so both truncation and interpolation are covered. The matrix is only a way to group the bilinear monomial sums by total power before interval evaluation.

See the verification log [verify_modes-output.txt](verify_modes-output.txt). This argument is a local research extension. General conformal maps introduce further angular interactions in both $\rho\psi$ and $WH$. Those terms still need a simultaneous estimate before one can draw a conclusion for all convex sections.
