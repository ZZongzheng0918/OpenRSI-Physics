# Supplemental checks for the odd guided wave

This note uses the notation and numbering of the [submitted proof](https://github.com/ZZongzheng0918/pc-90963-floating-strip/blob/974903321ea4d577928e0f7ba40a4701c50ebf27/submission/proof.md). The persistence argument ends in §5. Here are additional details for §§6–10, including an analytic treatment of the threshold and bounds uniform in the width for the two-scale limit.

## 1. The frequency and its threshold (Theorems 2 and 3)

For the exterior displacement $w$ and surface potential $u_0$, the exact identity
$$
 (1-t)w^2+t(w-u_0)^2=(w-tu_0)^2+t(1-t)u_0^2
$$
explains the last term of (16). The interior coefficient is $d=\eta+(1-t)(1-\eta+\gamma)$. Every zero forces $\sqrt d<0.251$ by (3) with the extra nonnegative exterior term. Hence (17) holds there, with the explicit strict estimate
$$
 -m_a>2(0.5-0.45)(0.48-0.45)
 \left(\frac{\kappa}{\sinh(\kappa a)}\right)^2
$$
by (11)–(15). For $t<1$ the minimizing extended displacement is admissible. Holding it fixed bounds $m(a,t+s,\eta)$ above by $m(a,t,\eta)-sM/(2p)$ for either sign of $s$. Differentiability gives equality of the derivatives, so $\lambda'=-m_a/m_t<0$.

Here is a strengthened version of (19). Put $\rho=\sqrt{1-t}$ and let $P_q$ project onto $\sqrt{2q}\exp(-qz)$ for $q>0$. Write $T(y)$ for the operator with kernel
$$
 2(1+y)\sqrt{2+y}\exp(-(1+y)(z+z')) .
$$
The resolvent integral in §7 gives a difference of forms on $H^{1/2}$ represented on $L^2$ by
$$
 J_{1-\rho^2}-J_1=\rho\sqrt{2-\rho^2}\,P_{1-\rho^2}+\rho^2 W(\rho^2),\qquad
 W(s)=\frac1\pi\int_0^\infty
          \frac{T(y)-T(-s)}{(y+s)\sqrt y}\,dy .
$$
Indeed subtract $T(-s)$ under the integral at $s=\rho^2>0$ and integrate the constant exactly. The right side extends analytically in $\rho$ near zero, agreeing with the physical form difference for $\rho\ge0$. On $0\le y\le1$ use the divided difference of the analytic kernel $T$ for $|s|<1/4$. Its operator norm is bounded before the factor $1/\sqrt y$ by integrating $T'$ along the segment from $-s$ to $y$. For $y\ge1$ expand $(y+s)^{-1}$ in $-s/y$. The coefficients from $T(y)$ are uniformly bounded as operators because for every $f$
$$
 \int_1^\infty y^{-3/2}\langle f,T(y)f\rangle\,dy
 \le 4\sqrt3\int_0^\infty |\langle f,e_q\rangle|^2dq
 \le4\sqrt3\,\pi\|f\|^2 .
$$
The last step is the Schur estimate of §7. This justifies norm convergence of the power series for the weak integral. The $T(-s)$ tail is absolutely integrable in norm.

On the fixed interior strip the width pullback of §5 is analytic in $a$ near $a_*$, since only bounded Jacobian factors and their inverses occur. The edge trace is unchanged. The inverse of the coercive operator on homogeneous variations is locally analytic by its Neumann series, hence the minimum is analytic in $(a,\rho)$ after the extension just described. At threshold its $\rho$ derivative is $B_*=\gamma\sqrt2|\langle f_*,\psi\rangle|^2>0$. In fact (3) and the comparison with $we$ give $\|v(a_*)\|^2\le 3\|w_*'\|^2/2<0.377$, so the pairing is at least $1/\sqrt2-\sqrt{0.377}>0$. The implicit function theorem gives
$$
 \rho=\frac{D_*}{B_*}(a-a_*)+O((a-a_*)^2),\qquad
 1-\lambda(a)=\frac{D_*^2}{B_*^2}(a-a_*)^2+O((a-a_*)^3)
$$
on the guided side. This also verifies the power of the pairing in (20).

## 2. The single edge and the exponential coefficient (Theorems 4 and 5)

In (24), $y$ increases into an infinite plate, $w(0)=1$ and $G=w'(0)$. Both $w$ and $w'$ tend to zero at infinity by $H^2$ regularity. Expanding the first square on the right therefore contributes the boundary terms $-\alpha G^2-2qG-\alpha q$. This identity is used only on the half-line. For a finite-width guided mode, raise $\eta$ to $\eta'>\eta$ while retaining a strictly negative minimum. Persistence, already proved using (3), then gives $m_\infty(1,\eta')\le0$ by (22). Since $\partial_\eta m_\infty(1,\eta)=\int w^2>0$, the original limiting minimum is strictly negative. Dropping the water energy and using (24) with $A=2$ now yields
$$
 \eta+2(1-\nu)\sqrt\eta<\nu^2 .
$$
This implication uses no finite-interval square completion. It also excludes a finite guided mode at $\eta_c$.

For (25), the norm comparison in §8 controls $m_\theta$ even on the moving domain. Compare with the cut-off limiting minimizer on $(0,a)$, where the squared norm difference is bounded by the energy gap divided by the common coercivity constant. The derivative forms in (21) are uniformly bounded there, since the trace uses only the first unit strip. For the $t$ derivative the limit has $t<1$, so exterior coercivity is locally uniform. The $\eta$ derivative uses only $t\int w^2$. Thus the limiting derivative magnitudes are respectively $M/p$ for a single edge and $\int w^2$, both strictly positive.

Write $D'(s)=2s+c/(2s^{3/2})$ at the current parameters. With $b_a=C_a\kappa_a/\sinh(\kappa_a a)$, (12) and (26) yield
$$
 -m_a=D'(\ell_a)b_a^2+
 O(b_a e^{-0.9a}+e^{-1.8a}).
$$
In particular $D'(\ell_a)$ contains the water term $c\|\phi_{\ell_a}\|^2$. Since $C_a\to C_\infty\ge1/2$ and $\kappa_a\to\kappa_\infty\in(0,0.18]$, the error is $o(b_a^2)$. First integrate $|\theta'|=O(e^{-\kappa_\infty a})$ and use the smooth pole equation to get $a|\kappa_a-\kappa_\infty|\to0$. Integrating once more, the factor $4\kappa_\infty^2$ from $1/\sinh^2$ and the integral factor $1/(2\kappa_\infty)$ give exactly (25).

## 3. Uniform bounds for the two-scale sums (Theorem 6)

Here is a direct alternative to taking limits of changing meshes. Let $g=\gamma^{1/4}\ge1$ in this section only, $A=a/g^5$, $\sigma=\eta g^6$, and $F=F(A,\sigma)$ as in (30). For all three comparison operators of §10 put $b=b_0$, $d=d_0$ and
$$
 r_0=(2\sqrt d+b/g^2)^{-1/2}.
$$
At every $a>0$, $0<\eta<1$, the sums of (29) satisfy
$$
 r_0-\frac1{ag}\le\frac Rg\le r_0+\frac1{ag}+\frac{72}{g^2},
 \qquad 0<P\le\frac6g. \tag{A}
$$
For $b=2$ and $1\le d\le3/2$ one also has
$$
 \frac{F}{1+4/g^4}-\frac{2\sqrt2}{g^7}
 \le\frac{Q_0}g\le F+\frac3{g^4}. \tag{B}
$$

To prove (A), set $x=k/g$, $\beta=b/g^2\le3$ and
$V=U(gx)/g^2=(\beta+d x^2)^{-1}+2/g^2+\eta/(g^4x^2)$.
With $V_0=(\beta+d x^2)^{-1}$,
$$
 x^2+V\ge x^2+V_0=\frac{1+\beta x^2+d x^4}{\beta+d x^2}
 \ge \frac{1+x^2}{6}.
$$
Thus $P\le(6/g)\tanh(ag)$ by the mixed-boundary Green sum in §10. The function $V/(x^2+V)$ decreases from one to zero. Its midpoint sum for the integral with factor $2/\pi$ differs from that integral by at most $1/(ag)$, by half the mesh times its total variation before multiplying by $2/\pi$. Replacing $V$ by $V_0$ decreases the integrand by
$$
 \frac{x^2(V-V_0)}{(x^2+V)(x^2+V_0)}
 \le\frac{72}{g^2(1+x^2)} .
$$
The integral of $(1+\beta x^2+d x^4)^{-1}$ times $2/\pi$ equals $r_0$. To see it scale $u=d^{1/4}x$, average the integral with its image under $u\mapsto1/u$, and substitute $u-1/u$.

For (B) put $B=\eta+\gamma k^2/2$ and $D=k^4+2k^2+\eta+\gamma k^2/(2+d k^2)$. Then
$$
 \frac{1}{(1+4/\gamma)B}-\frac{2/\gamma}{\gamma/2+k^2}
 \le\frac1D\le\frac1B+\min(d/\gamma,k^{-4}).
$$
For the left bound use $D\le(1+4/\gamma)B+k^4$ and bound the loss from adding $k^4$ using $(1+4/\gamma)B\ge\gamma k^2/2$. For the right bound drop $k^4+2k^2$. The resulting excess over $1/B$ is largest at $\eta=0$, where it is $d/\gamma$. Also $1/D\le k^{-4}$.

Sum with weight $2/a$ on the mixed mesh. The $1/B$ sum is exactly $gF$ by the same Green formula, and the subtracted sum is at most $(2/\gamma)^{3/2}$. For a nonnegative decreasing function the weighted sum is at most $4/\pi$ times its integral by using the left half of every mesh cell. For the minimum on the right this gives $16(d/\gamma)^{3/4}/(3\pi)<3/g^3$. Division by $g$ proves (B).

Along every scaling in §10, $F$ remains bounded and $ag\to\infty$. Using the two $b=2$ comparisons for $C_{11}/g$ gives limit $F(A_0,\sigma_0)$, with $\sigma_0$ the limiting scaled detuning. Using the two $d\to1$ comparisons for $gC_{22}$ gives limit $\sqrt2$. For the difference from the lower Gram matrix, positivity bounds the absolute cross entry by the geometric mean of the two diagonal differences, hence by $o(1)$. The lower cross entry is $O(g^{-2})$. This recovers the score limit, including $A_0=\infty$ when $\sigma_0>0$ and finite $A_0$ when $\sigma_0=0$. At limiting ratio one the score stays below one at every fixed finite scaled width. Persistence then forces every existing onset to escape all such widths.

As an independent finite check of the bounds take $g=100$, $\nu=1/2$, $\sigma=1/8$. Now $F=4\tanh(A/2)$ and the comparison score is $(P/R+\sqrt{Q_0/R+(P/R)^2})/2$. With $b=2$, (A)–(B) give an upper comparison below $0.998$ at $A=3/2$, $d=3/2$, and a lower comparison above $1.032$ at $A=2$, $d=1$. The score increases with $Y$ by maximizing the ratio over $GJ>0$ in §10 of the proof. Here $G,J$ are the slope and integral functionals in that section. The optional script `late_check.py` checks the two signs by rational arithmetic. The analytical derivation above supplies the uniform limits.
