# An endpoint obstruction without an onto hypothesis

This lemma replaces the endpoint rank assumption in [Zhang and Cui, Section 10](https://github.com/DelicateNorman/odd-swimmer-locking/blob/866f232b5812b29cb4871fe5a170659f90ea574c/proof.md). It applies at finite amplitude.

**Claim.** Suppose a closed $H^1$ stroke repeats after $H=T/2$, minimizes the unrestricted effort under a fixed nonzero forward endpoint, has $DJ\ne0$ on closed strokes, and stays in $|\alpha_\pm|\le0.60$. Write its first-half motion as $h=(v,R)$ in $SE(2)$, starting at the identity. Then
$$
 R=I,\qquad v_y=0.
$$
The same holds under the absolute-value constraint by fixing the sign locally. This is a necessary condition. It does not by itself rule out a repeated minimizer with exactly this half-motion.

## Reconstruction and first variations

Put $a=\alpha_-$, $b=\alpha_+$, $s=(a+b)/2$, $d=(a-b)/2$. Let $g=(X,R_\theta)$ be the physical pose, $J_0(x,y)=(-y,x)$, and $A_a,A_b$ the body connection columns $-B^{-1}E$ of the cited note. Thus
$$
 g^{-1}\dot g=A_a\dot a+A_b\dot b,\qquad
 [(u,\omega),(w,\gamma)]=(\omega J_0 w-\gamma J_0 u,0).
$$
Define $F=\partial_a A_b-\partial_b A_a+[A_a,A_b]$ and $D_i F=\partial_i F+[A_i,F]$, with $A_s=A_a+A_b$, $A_d=A_a-A_b$. Here and below $F$ remains the curvature coefficient in the original $(a,b)$ coordinates.

The endpoint map is smooth on the closed $H^1$ shape space. Indeed the embedding into continuous paths permits smooth superposition by the connection, followed by multiplication by the $L^2$ velocity, integration of the heading, and integration of the rotated translation rate. For variations supported inside an interval, the right-trivialized endpoint variation equals
$$
 \delta g_{\rm end}\,g_{\rm end}^{-1}=
 \int \operatorname{Ad}_{g(t)}F(a(t),b(t))\,
 (\delta a\,\dot b-\delta b\,\dot a)\,dt .
 \tag{1}
$$
Indeed the time derivative of $\delta g\,g^{-1}$ is $\operatorname{Ad}_g\delta(g^{-1}\dot g)$. Integrate by parts the derivatives of the variation, using
$\frac d{dt}\operatorname{Ad}_g C=\operatorname{Ad}_g(\dot C+[g^{-1}\dot g,C])$.
This derivation works for absolutely continuous curves. The adjoint is
$\operatorname{Ad}_{(X,R)}(u,\omega)=(Ru-\omega J_0X,\omega)$.

Set $K(t)=\operatorname{Ad}_{g(t)}F(a(t),b(t))$ on the first half. If a constant covector kills the first-half integrals (1) for all supported variations, it kills $K(t)$ everywhere on the half. In fact the fundamental lemma gives this almost everywhere where the shape velocity is nonzero. On any connected component where the continuous pairing is nonzero the velocity would vanish almost everywhere, so the shape, pose and pairing would be constant. By continuity such a component could only be the entire half, which is impossible for the given nonzero endpoint.

## The sign that excludes a line

Define
$$
 W_i=F_x(D_i F)_\theta-F_\theta(D_i F)_x,\quad i=s,d .
$$
The exact polynomial calculation below proves $W_s>0$ throughout the box.

If $K(t)$ belongs to one fixed line, $K(t)$ and $\dot K(t)$ are dependent almost everywhere. Applying $\operatorname{Ad}_{g(t)}^{-1}$ gives
$$
 W_s\dot s+W_d\dot d=0.
 \tag{2}
$$
The same equation holds if $K_\theta=F_\theta$ vanishes identically, since then both the angular component and its derivative vanish.

Equation (2) forces identity motion on a closed shape. In fact $\dot s=f(s,d)\dot d$ with $f=-W_d/W_s$ smooth near the compact stroke. Extend $f$ smoothly with compact support outside a neighborhood of the stroke, and solve $S'(\xi)=f(S(\xi),\xi)$ through its initial point. The two absolutely continuous functions $s(t)$ and $S(d(t))$ coincide by uniqueness with integrable Lipschitz bound $C|\dot d(t)|$. The pose reconstruction along this graph is likewise a single-valued function of $d$ obtained by an ordinary differential equation. The return to initial $d$ restores the initial pose, contradicting the endpoint. No simplicity, nonvanishing speed or regular parametrization is assumed.

## Consequence for a repeated minimizer

The full pose is $h^2=(V,R^2)$ with $V=v+Rv$. Its forward differential on a right-trivialized variation is the covector
$L(u,\omega)=e_x^\top(u+\omega J_0 V)$.
The first and second copies of a supported half variation therefore contribute $L$ and $L\operatorname{Ad}_h$ on (1), respectively.

If the full forward derivative is zero, both covectors kill $K$ separately. Unless $R=\pm I$, their translation rows are independent. This would confine $K$ to one line, already excluded. The case $R=-I$ gives $V=0$ and is impossible. For $R=I$ their difference is the pure angular covector $-v_y\,d\theta$, which forces $v_y=0$ by (2).

Now suppose the full forward derivative is nonzero. A Lagrange multiplier gives $DJ=-\lambda D x(T)$, with $\lambda\ne0$ by hypothesis. Effort is invariant under the half-shift, so the two copies have equal effort differentials. Hence
$$
 \Lambda K(t)=0,\qquad
 \Lambda=L-L\operatorname{Ad}_h
   =\big(e_x^\top(I-R),-v_y\big).
 \tag{3}
$$

Here the shape is real analytic on the open **full** interval, including its midpoint. To justify this, eliminate the rigid rates. The effort integrand is a quadratic in shape velocity with analytic coefficients and positive definite velocity Hessian. Indeed the coefficient of velocity in the command is an invertible constant matrix times the positive Schur complement of the positive resistance. For compactly supported full-interval variations (1) gives the right-hand side of the Euler–Lagrange equation as an analytic function of shape and pose, linear in velocity. Thus the weak time derivative of the effort momentum is in $L^1$, since the remaining shape partial derivative is at most quadratic in the $L^2$ velocity. Momentum is absolutely continuous. Solving for velocity gives an analytic first-order autonomous system in momentum, shape and pose, whose solutions are real analytic. The coefficients are analytic along the whole trajectory by invertibility of the resistance blocks.

Consequently $\Lambda\operatorname{Ad}_{g(t)}F(a(t),b(t))=0$ extends from the first half to the entire open interval by the identity theorem. On the second half, $g(t+H)=h g(t)$. Thus both $\Lambda$ and $\Lambda\operatorname{Ad}_h$ kill $K$ on the first half. When $R\ne\pm I$, their nonzero translation rows differ by a rotation through an angle other than zero or pi. They are independent, again forcing the impossible fixed line. The cases $R=\pm I$ reduce as above. This proves the claim.

## Integer certificate for the sign

Take $p=\tan(a/2)$ and $q=\tan(b/2)$. Their absolute values are at most $31/100$, since $\sin(0.3)\le0.3-0.3^3/6+0.3^5/120$ and $\cos(0.3)\ge1-0.3^2/2$. Use the entries of $B,E$ in Section 10 of the cited note, scaled jointly by $12(1+p^2)^2(1+q^2)^2$. By the adjugate formula write $A_a=P/D$, $A_b=Q/D$ for polynomial vectors and a positive determinant denominator. Use differential operators $L_a=(1+p^2)\partial_p$, $L_b=(1+q^2)\partial_q$ and $L_s=L_a+L_b$, each twice the respective angle derivative. Form
$$
 f=D(L_a Q-L_b P)-(L_aD)Q+(L_b D)P+2[P,Q]=2D^2F .
$$
One can divide $f$ by any common positive polynomial factor, since in the wedge the derivatives of that scalar cancel. The sign to test is that of
$$
 D(f_x L_s f_\theta-f_\theta L_s f_x)-2f_\theta[P+Q,f]_x.
$$
Indeed this is $2D$ times the corresponding wedge for the rescaled curvature.

[endpoint_check.py](endpoint_check.py) uses only integer arithmetic. It removes common positive factors consisting of integers and powers of $1+p^2,1+q^2$. The final polynomial has bidegree $(20,20)$. On each quadrant put $(p,q)=(\sigma\,31u/100,\tau\,31v/100)$ with $0\le u,v\le1$ and signs $\sigma,\tau=\pm1$. For each power $u^i$ the coefficient at Bernstein index $k$ of degree $m$ is $\binom{k}{i}/\binom{m}{i}$, zero when $i>k$. Apply this in both variables. The checker multiplies by the positive common denominator $100^{m+n}m!n!$. All 441 coefficients per quadrant are positive. The Bernstein basis is nonnegative and sums to one, proving the required sign everywhere. The [run record](endpoint_results.txt) includes the minimum-to-maximum ratio in each quadrant.
