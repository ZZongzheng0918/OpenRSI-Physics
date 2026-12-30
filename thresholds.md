# A moving silence threshold

This strengthens [the fixed-threshold theorem](proof.md). Suppose $0<p_X<1$ depends on $X$ but is fixed during the inner limit, and that
$$
 \log(1/p_X)=o(X),\qquad \log(1/(1-p_X))=o(X).
$$
Then the same outer limit $K_d$ holds, with either class of strategies. This includes, for example, prescribed false-alarm allowances $e^{-\sqrt X}$. The proof gives no conclusion for a prescribed exponentially small false-alarm allowance.

## Exponentially small negative mass

For the smooth signed density $b$ used in §2 after regularization, in fact there exists $c_b>0$ with
$$
 \|b^{*k}\|_1=1+O_b(e^{-c_b k}).
$$
Write $M(y)=\int e^{y\cdot\xi} b(\xi)\,d\xi$. On a small closed ball about zero this is strictly positive. Set $b_y(\xi)=e^{y\cdot\xi}b(\xi)/M(y)$. Its mean and covariance are $\beta_y=\nabla\log M(y)$ and $C_y=\nabla^2\log M(y)$. Shrink the ball so that $C_y$ is uniformly positive definite. The centered transforms have a uniform Gaussian upper bound in modulus near zero by Taylor expansion and uniform derivative bounds. Away from zero their moduli are uniformly below one after another shrink of the ball, by compactness on annuli, strictness at $y=0$, and the uniform Schwartz bounds at infinity. Thus every $b_y$ satisfies the hypotheses of (2).

Uniformly in this ball,
$$
 k^{d/2}b_y^{*k}(k\beta_y)=(2\pi)^{-d/2}(\det C_y)^{-1/2}+o(1).
$$
Indeed the Fourier inversion proof in §2 uses a uniform cubic Taylor remainder on bounded rescaled sets, the common Gaussian bound up to $r\sqrt k$ and a uniform exponentially small integral beyond. The real left side is therefore positive for every such tilt and all large $k$. The inverse function theorem applied to $\beta_y$ gives a fixed cube $\|\xi-\beta_0\|_\infty<\delta$ of attainable means. Since
$$
 b_y^{*k}(z)=e^{y\cdot z}b^{*k}(z)/M(y)^k ,
$$
the entire central region $\|z-k\beta_0\|_\infty<k\delta$ has nonnegative density $b^{*k}(z)$.

For the remaining region take the $2d$ tilts $y=\pm t e_j$ at a small fixed $t>0$ such that $\log M(y)-y\cdot\beta_0\le t\delta/2$. On the part where $y\cdot(z-k\beta_0)\ge kt\delta$,
$$
 \int |b^{*k}(z)|\,dz\le e^{-kt\delta/2}\|b_y^{*k}\|_1 .
$$
These sets cover the complement of the central region and (2) bounds the norms at the finitely many tilts. The negative mass is exponentially small. Total signed mass is one, proving the claim.

This gives $1-\|b_k\|_1^{-2}=O_b(e^{-c_b k})$ for the parallel strategy in §2. For fixed $T,\eta,b$ the integer $k$ grows linearly in $X$, so this loss is strictly below $1-p_X$ eventually. The discretization is taken in the inner limit, where the positive remaining slack is fixed. Thus the lower bound on the rate still applies.

## Origin probability allowed to decay

In §3 take $m=\lceil1+\log(1/p_X)\rceil$ and replace the multiplier by
$$
 W\!\left(\sqrt{X/m}\,x\right)^m .
$$
Its frequency support is compactly inside $\sqrt{Xm}\,\Delta$. Fix $C$ such that $|W(u)|\le e^{-1}$ for $\|u\|_\infty\ge C$. Outside $\|x\|_\infty<C\sqrt{m/X}$ the product has modulus at most $e^{-m}<\sqrt{p_X}$. The peak shift therefore costs dilation at most $1+C\sqrt{m/X}$. At each fixed $X$ the multiplier still decays at infinity. Consequently
$$
 -\log e^{\rm adaptive}_{p_X}(X)
 \le K_d(1+C\sqrt{m/X})(X+\sqrt{Xm})+\log(1/p_X).
$$
Divide by $X$ and use $m=o(X)$. This proves the matching upper rate.
