# A simultaneous estimate for all conformal modes

Zongzheng Zhang, Tsinghua University  
Research continuation for [Physics Commons PC-90962](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605)

**Scope.** Normalize area to $\pi$, set $r=P/(2\pi)$ and $k=\sqrt{\omega}$. For every convex section other than a translated disk, we obtain strict comparison of the integrated flow amplitude with the disk if any one of the following holds.
$$
 \omega\le14,\qquad r\ge1.055,\qquad k(r-1)\ge1.25 .
$$
Through $\omega=576$ the third threshold improves to $0.285$.
We also treat several classes of shapes beyond these ranges. A general proof at intermediate frequencies is still missing. The first nine sections give direct bounds for many modes. The following appendices develop the phase, heat and shape arguments. Equation numbers are local to each appendix.

The [single-mode estimate](phase.md) does not allow summing its conclusions when several modes are present. Here we use a complex trial that reproduces the exact linear response of every mode simultaneously. We estimate interactions at cubic order using the available loss in their output frequencies. The remainder is of fourth order in the size of the conformal perturbation. No bandwidth cutoff or restriction on the relative phases of the input coefficients is imposed.

## 1. Statement and certificate

Use the notation of [Appendix A](conformal.md) and the [stability note](proof.md). The unit disk is $B$. For any bounded open convex planar section of area $\pi$, take the Riemann map at a point of maximum conformal radius. With $a>0$,
$$
 F(\zeta)=a_0+a\zeta+\sum_{n\ge3}a_n\zeta^n,\qquad
 p_n=n|a_n|^2,\quad \mu=\sum p_n=1-a^2,\quad \nu=\sum p_n/n .
$$
Write $\delta=|Q_B|/\pi$, $s=i\omega$, $k=\sqrt\omega$, $z=\sqrt s$, $D_j=zI'_j(z)/I_j(z)$ and $A=(D_2+2)/(D_1+1)$.

**Simultaneous comparison.** For a nondisk, the strict inequality $|Q_\Omega|<|Q_B|$ holds at every frequency from zero to the given endpoint whenever $\mu$ is at most the indicated bound.
$$
\begin{array}{r|ccc}
 \omega_{\max}& H & G & \mu_{\max}\\ \hline
 10&0.0106&0.23&0.0055\\
 16&0.0037&0.11&0.0014\\
 25&0.00165&0.045&0.0004\\
 36&0.00109&0.017&0.00016\\
 49&0.00075&0.0074&0.000067\\
 64&0.00052&0.0035&0.000028\\
 100&0.00028&0.00098&0.0000055\\
 144&0.000165&0.00031&0.0000012\\
 256&0.000073&0.000052&0.00000011
\end{array}
$$
These are sufficient conditions with conservative constants. The comparison through $29/4$ without any shape restriction is already in Appendix A.

## 2. The exact trial and its diagonal term

Use the normalized integral $[f]=\pi^{-1}\int_B f$, write $D=-\Delta_D$, $R_\rho=(D+s\rho)^{-1}$, $R_1=(D+s)^{-1}$. Put
$$
 g=F'-a,\quad U=g+\bar g,\quad M=|g|^2-\mu,\quad
 \rho=|F'|^2=1+aU+M,\qquad v=1-su_B .
$$
By (C1) the normalized change in response is
$$
 Z=\frac{Q_\Omega-Q_B}{\pi}
   =[(aU+M)(1-v^2)/s]+[f R_\rho f],\qquad f=v(aU+M).
$$
With $\Phi=R_1(vU)$ choose the trial $a\Phi$. The bilinear resolvent identity gives
$$
 \begin{aligned}
 Z={}&Z_2+2a[vM\Phi]-sa^3[U\Phi^2]\\
     &-\mu[vU\Phi]-sa^2[M\Phi^2]+[eR_\rho e],\\
 Z_2={}&[M(1-v^2)/s]+[vU\Phi],\\
 e={}&vM-sa(aU+M)\Phi .
 \end{aligned}\tag{M1}
$$
Indeed $e=f-(D+s\rho)a\Phi$ and the radial first variation paired with $U$ vanishes. Thus the error source has no term linear in the coefficients. All products in (M1) are bilinear, without a conjugate.

Orthogonality and the fixed-frequency disk Hessian give the exact diagonal term
$$
 Z_2=-\frac{Q_B}{\pi}\sum_{n\ge3}p_n b_n,\qquad
 b_n=\frac{A(D_{n-1}-D_1)}{n}.                              \tag{M2}
$$
For clarity, first take one coefficient $a_n=\epsilon$ and linear term $\sqrt{1-n\epsilon^2}$. The radial boundary is $1+\epsilon\cos((n-1)\theta)+O(\epsilon^2)$ in every smooth norm. The coefficient at order two in the radius has mean $-1/4$ by area. Formula (4) in the stability note still applies because only this mean contributes at order two to the integrated flow. Indeed any extra mean-zero second-order boundary data give a homogeneous correction with zero disk integral. This gives (M2) on that mode, and rotation removes its phase. In (M1) the first term involving $M$ is radial after angular averaging, while the other quadratic term pairs opposite frequencies. This proves (M2) for finite sums and then for general $g$ by $L^2$ convergence of its Taylor series.

## 3. Resonant triples

Put $t=|\zeta|^2$. Each Fourier coefficient of $\Phi$ at angular index $\pm(n-1)$ is bounded in modulus by
$$
             |a_n|(1-t)t^{(n-1)/2}/4.                      \tag{M3}
$$
In fact $|v|\le1$, and on each mode the heat semigroup of the radial Dirichlet operator with potential $(n-1)^2/r^2$ preserves positivity. This follows by the maximum principle, or approximation by annuli with Dirichlet data. Integrating that semigroup against $e^{-i\omega t'}$ and taking absolute values gives domination by the unshifted radial Green operator. Applied to $n r^{n-1}$ it gives exactly $(1-r^2)r^{n-1}/4$.

Define
$$
 c_l=\frac12+\frac{\omega(2l+1)}{4l(l+1)(l+2)},\qquad
 T=\sum_{l\ge5}c_l^2\frac{l-4}{l}p_l.
$$
Then
$$
 |2a[vM\Phi]-sa^3[U\Phi^2]|
 \le\sum_{m,n\ge3}c_{m+n-1}|a_m a_n a_{m+n-1}|
 \le\nu\sqrt T\le\frac\mu3\sqrt T .                            \tag{M4}
$$
For the first product the constant $-\mu$ disappears. The only interaction has $l=m+n-1$, since $l-1=(m-1)+(n-1)$. The term with $\Phi$ on mode $m-1$ is bounded after including both signs and the factor two by
$$
 n l\int_0^1 t^{l-1}(1-t)\,dt=\frac{n}{m+n}
$$
times the coefficient product. Averaging the ordered pairs $(m,n)$ and $(n,m)$ gives $1/2$. For $U\Phi^2$ the two signs and the choices of the harmonic factor $U$ give a coefficient
$$
 \frac{l+m+n}{8}\int_0^1 t^{l-1}(1-t)^2\,dt
 =\frac{2l+1}{4l(l+1)(l+2)} .
$$
The ordered sum counts the two smaller indices even when they coincide, with the ordinary multiplicities from squaring. Finally Cauchy--Schwarz on the ordered pairs gives (M4) since each $l$ has $l-4$ representations. In particular, if the support has no such triples, this entire contribution is zero.

## 4. The fourth-order error

All norms below use the area normalization $1/\pi$. Let $\|\cdot\|_{-1}$ denote the dual of the gradient norm on $H^1_0(B)$. Angular orthogonality, (M3) and Cauchy--Schwarz give
$$
 \begin{aligned}
 |\Phi|^2&\le\frac{\mu(1-t)^2}4\sum_{n\ge3}\frac{t^{n-1}}n
       \le\frac{\mu t^2(1-t)}{12}\le\frac\mu{81},\\
 [|\Phi|^2]&\le\sum_{n\ge3}\frac{p_n}{4n^2(n+1)(n+2)}\le\mu/720,\\
 |[vU\Phi]|&\le\sum_{n\ge3}\frac{p_n}{2n(n+1)}\le\mu/24 .
 \end{aligned}
$$
Thus $|[M\Phi^2]|\le\mu^2(1/81+1/720)$. Also
$$
 \|vM\|_{-1}\le\mu/\sqrt2,\qquad
 \|M\Phi\|_{-1}\le\mu^{3/2}/(9\sqrt2) .
$$
Indeed the positive Green kernel permits majorization by $|g|^2+\mu$. Each summand has dual norm at most $\mu/\sqrt8$ by the four-index estimate (C5) in Appendix A and the disk torsion value. For any $j$ in $L^2$, symmetry and positivity of the Green kernel give
$$
 \|j\|_{-1}^2\le [|j|^2 D^{-1}1]=[(1-t)|j|^2/4]
$$
by bounding $2|j(x)j(y)|$ by the sum of the squares. In particular
$$
 \|U\Phi\|_{-1}^2\le\frac{\mu}{24}\sum_{n\ge3}np_n
      \int_0^1t^{n+1}(1-t)^2\,dt\le\mu^2/840 ,
$$
the largest factor occurring at $n=3$. The real part of the weak equation tested against the conjugate solution gives $|[eR_\rho e]|\le\|e\|_{-1}^2$. Consequently the last three terms in the first two lines of (M1) have combined modulus bounded by $C(\omega,\mu)\mu^2$, where
$$
 C=\frac1{24}+\omega(1/81+1/720)+
 \left(\frac1{\sqrt2}+\frac{\omega}{\sqrt{840}}+
           \frac{\omega\sqrt\mu}{9\sqrt2}\right)^2.            \tag{M5}
$$
All these estimates apply to the full map. For example the bound for $\Phi$ gives uniform convergence of its mode series by applying it to the tails. Products of two Taylor truncations of $g$ converge in $L^1$. The dual bound for the positive density $|g|^2$ passes by lower semicontinuity on compactly supported tests. The weighted weak form is continuous by the change of variables in Appendix A. This justifies (M1) and passage to the limit in the cubic sums even for a rough convex boundary.

## 5. Absorbing every cubic term

On each consecutive frequency interval in the table, starting with $29/4$, verify_mixture.py [verify_mixture.py](verify_mixture.py) checks
$$
 |b_n|<2,\qquad
 \delta\operatorname{Re} b_n>H+G c_n^2 (n-4)_+/n
 \quad(n\ge3).
$$
Since $|1-u|\le1-\operatorname{Re}u+|u|^2/2$, (M2) gives a loss of at least $H\mu+GT-2\delta\mu^2$ before the error terms. Use (M4), (M5), $\delta\le1/8$ and complete the square in $\sqrt T$ to obtain
$$
 \frac{|Q_B|-|Q_\Omega|}{\pi}
 \ge H\mu-\left(C(\omega,\mu)+\frac14+\frac1{36G}\right)\mu^2 .       \tag{M6}
$$
The verifier checks strict positivity at each upper endpoint using $\mu_{\max}$, which suffices by monotonicity after dividing by $\mu>0$. Equality therefore requires a disk.

The check uses Arb with 100-bit midpoint precision and outward error bounds. The recurrence $D_j=j+i\omega/(D_{j+1}+j+1)$ starts at $j=144$ enclosed by $|D_{144}-144|\le\omega/290$, see (7) of the stability note. The normalized disk modulus is $1/|(D_2+2)(D_1+1)|$. For $n\ge112$ it suffices to use
$$
 |b_n-A|\le\frac{|A|}{112}\left(|D_1+1|+\frac{\omega}{224}\right),
 \qquad c_n\le c_{112}.
$$
The script subdivides until every inequality follows for each closed interval. Recorded output [verify_mixture-output.txt](verify_mixture-output.txt) covers 7244 frequency intervals and the entire mode range.

**A geometric version.** No conformal map computation is needed if $r-1\le\mu_{\max}/7$ where $r=P(\Omega)/(2\pi)$. Indeed write $D_*=r^2-1$ and $c=1-T_\Omega/T_B$ for the relative steady torsion deficit. By [the torsion estimate (L3)](low.md) and (C6),
$$
 \tfrac23\mu(1-\mu)\le c\le 2D_* /(1+2D_*).
$$
For $r-1\le0.001$ the right side is at most $0.004002$. Hence $\mu<0.72$ by (C7) and then $\mu<0.01$ by the displayed inequality. Substitution gives $\mu\le7(r-1)$. In particular the last column supplies explicit frequency-dependent perimeter neighborhoods. It does not cover the entire range below the separate global perimeter threshold.
