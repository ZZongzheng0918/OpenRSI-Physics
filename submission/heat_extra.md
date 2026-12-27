# Heat inequalities from a translated Brownian hull

Zongzheng Zhang, Tsinghua University  
A further comparison for [PC-90962](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605)

**Theorem.** Let $\Omega$ be a bounded open convex planar section of area $\pi$, and $B$ the unit disk. For the zero-trace solution of $(-\Delta+i\omega)u=1$ put $Q_\Omega=\int_\Omega u$. If $r=P(\Omega)/(2\pi)\ge 53/50$, then $|Q_\Omega|<|Q_B|$ at every positive frequency.

We use the [global comparison](global.md), [heat curvature lemma](curvature.md) and [low-frequency theorem](conformal.md). The new estimates concern the entire spectral measure of a convex domain. They impose no condition on the number or orientation of modes. The case $1<r<53/50$ remains subject to the other exclusions in those notes.

## 1. Two additional spectral tests

Use $k=\sqrt\omega$, $x=k/r$ and $y=\lambda/k^2$, where $\lambda$ runs over the positive Dirichlet eigenvalues. Write $\mathbb E$ for the spectral average with weights $|\int_\Omega\varphi_j|^2/\pi$ for an orthonormal eigenbasis, and $\mathbf E$ for Brownian expectation. For $p>0$ put $s=p/k$, $z=rs=p/x$ and $u=p^2y$. Thus
$$
 H(s^2)=\mathbb E e^{-u},\qquad F_\Omega=i k^2 Q_\Omega/\pi=\mathbb E\frac{1+i y}{1+y^2}.
$$
Here $H$ denotes normalized heat content. Alongside $L(u)=e^{-u}$ and $J(u)=(u/2-u^2)e^{-u}$ use
$$
 G_0(u)=(1+u)e^{-u},\qquad G_1(u)=(1+u-2u^2)e^{-u}.
$$
Define the increasing functions
$$
 T(z)=1.129\,z\,\frac{1+z^2}{2+z^2}e^{-1/z^2},
 \qquad U(z)=0.847\,z^3 e^{-1/z^2}.
$$

We claim the simultaneous bounds
$$
\begin{aligned}
 \mathbb E L(u)&\le 1-2.25675z+1.387z^2,\\
 \mathbb E J(u)&\le-\tfrac12\max\{0,(z/r)^2-T(2z)-U(z)\},\\
 \mathbb E G_0(u)&\le 1-1.128375z+T(z),\\
 \mathbb E G_1(u)&\le 1-2.25675z+T(2z).
\end{aligned} \tag{E1}
$$
The first inequality is (20) of the global comparison. The three others exploit the change in area before the last scale at which a Brownian hull fits in the section.

## 2. The pathwise estimates

Let $K$ be the convex hull of planar Brownian motion $B_t$, $0\le t\le1$, started at zero with generator $\Delta$. Use the geometry of Sections 9 and 12. With $D=\overline\Omega$ write
$$
 D_s=D\ominus sK,\quad g(s)=|D_s|/\pi,\quad
 M=V(D,K)/\pi,\quad a=|K|/\pi.
$$
Here $\ominus$ is erosion and $2V(C,K)=\int h_C\,dS_K=\int h_K\,dS_C$ is twice the mixed area. We have $H(s^2)=\mathbf E g(s)$, $\mathbf E M=2r/\sqrt\pi$ and $\mathbf E a=1$. Almost surely $g$ is convex, positive up to a finite extinction scale $\tau>0$ and zero thereafter. On $0\le s<\tau$,
$$
 g'(s)=-2V(D_s,K)/\pi,\qquad g'(0+)=-2M .
$$
The polygon derivative formula in Section 9 extends to this interval by outer approximation. Indeed one can pass to the limit in the integral of the derivative on any compact interval before extinction, using monotone convergence of the convex bodies and boundedness of their support functions. Continuity of the limiting mixed area also follows from the concavity below and right continuity at zero.

Minkowski interpolation gives $(1-t)D_b+tD_c\subset D_{(1-t)b+tc}$ for $0\le t\le1$. The support integral makes $V(D_s,K)$ concave in $s$ before extinction. Therefore $g'$ is convex there. Its derivative $q=g''$ has a nondecreasing representative, and $q\ge2a$ by $D_s\supset D_{s+h}+hK$ and additivity of mixed area. In particular
$$
 g(s)=1-2Ms+\int_0^s(s-v)q(v)\,dv
$$
before extinction. The integral at zero is justified by continuity of $g'$ there and monotonicity of its derivative. The identities and monotonicity give
$$
 \begin{aligned}
 g(s)-\tfrac{s}{2}g'(s)
   &=1-Ms+\int_0^s(s/2-v)q(v)\,dv\le 1-Ms,\\
 g(s)-\tfrac{s^2}{2}g''(s)&\le 1-2Ms .
 \end{aligned}
$$
The first integral is nonpositive by pairing $v$ with $s-v$. The second inequality holds almost everywhere by bounding $q(v)$ by $q(s)$ in the area formula. After replacing the two right sides by their positive parts these inequalities hold distributionally on the entire positive half-line. The extension is continuous at extinction, and any atom of $g''$ there has nonnegative sign. Also $g''\ge 2a\,\mathbf1_{\{s<\tau\}}$ in distributions.

Average against nonnegative smooth compactly supported tests and differentiate $H(s^2)$ with respect to $s$. The two left sides become $\mathbb E G_0$ and $\mathbb E G_1$, and $-s^2(d^2/ds^2)H(s^2)/4=\mathbb E J$. To control the last expression, the area formula and $q\ge2a$ give $a\tau^2\le2M\tau-1$. If $\tau\le s$, set $v=s/\tau\ge1$. Then
$$
 s^2a\le2Ms\,v-v^2\le (2Ms-1)_+ +(Ms-1)_+^2,
$$
by maximizing the quadratic on $v\ge1$. This last bound also holds with $s^2 a\,\mathbf1_{\{\tau\le s\}}$ on the left for every path.

## 3. Centering the path at half its endpoint

Put $d\nu=dS_D/(2\pi r)$. This is a probability measure on the unit circle and $\int n\,d\nu(n)=0$. Translating $K$ by $-B_1/2$ leaves its mixed area unchanged, so
$$
 M/r=\int\big(h_K(n)-B_1\cdot n/2\big)\,d\nu(n).
$$
By Jensen's inequality the expectation of any convex function of $M/r$ is bounded above by its expectation for the single random variable
$$
 W=\max_{0\le t\le1} X_t-X_1/2,
$$
where $X$ is one coordinate of the motion. We use this for positive parts and their squares.

The density of $W$ on the positive half-line is $4w^2e^{-w^2}/\sqrt\pi$. To check it, write $f(b)=e^{-b^2/4}/(2\sqrt\pi)$. By reflection, the density in $b$ of an endpoint $b$ with maximum at most $m$ is $f(b)-f(2m-b)$ for $m\ge\max(0,b)$. Differentiate in $m$, set $w=m-b/2$ and integrate $2w f(2w)$ over $-2w\le b\le2w$.

For $z>0$ direct integration now gives
$$
\begin{aligned}
 \mathbf E(z W-1)_+
   &=2z e^{-1/z^2}/\sqrt\pi-\operatorname{erfc}(1/z)\le T(z),\\
 \mathbf E(z W-1)_+^2
   &=(1+3z^2/2)\operatorname{erfc}(1/z)-z e^{-1/z^2}/\sqrt\pi\le U(z).
\end{aligned}
$$
Indeed integration by parts in the Gaussian tail gives
$$
 \frac{2b}{1+2b^2}\frac{e^{-b^2}}{\sqrt\pi}
 \le\operatorname{erfc}(b)\le\frac{e^{-b^2}}{b\sqrt\pi}\qquad(b>0).
$$
Apply these estimates to $Ms=zM/r$, use $(1-v)_+=1-v+(v-1)_+$ and $\mathbf E M=2r/\sqrt\pi$, and substitute into the three inequalities of Section 2. The bounds $1.128375<2/\sqrt\pi<1.129$ and $1.5/\sqrt\pi<0.847$ suffice. Taking also $\mathbb E J\le0$ proves (E1). Distributional inequalities here give pointwise bounds since the final expressions are continuous for $s>0$.

## 4. A finite certificate for continuous parameters

For $1.06\le r\le1.12$ and $2.4\le x\le40$ the [certificate](heat_extra.json) proves
$$
 |F_\Omega|<B(rx),\qquad B(k)=|F_B(k)|.
$$
Here the $B$ without a time subscript denotes the disk response. The proof follows Section 10 of the global comparison with two additional functions and the strengthened bound on $J$. The [verifier](verify_heat_extra.py) imports the spectral nodes and integer exponential enclosure from [verify_stronger.py](verify_stronger.py). Use Python 3.10 or newer with assertions enabled.

    python -I -B verify_heat_extra.py

**Weights and coverage.** A row $[l,h,j,m,c,a,\mathrm{terms}]$ applies on $[l,h]/1000$ in $x$ and $[j,m]/1024$ in $\tan(\arg(F_\Omega)/2)$. The verifier partitions the $x$ axis at all row endpoints and checks that the angular intervals tile $[0,1]$ on each closed subinterval. Write $\phi=2\arctan((j+m)/2048)$ and divide $c,a$ and the term weights by $Q=10^7$. Each term $[i,b,w]$ uses the function $f_i=L,J,G_0,G_1$ in that order, starting at index zero, with $p=b/100\in[0.1,4]$. The weights are positive, $c>0$ and $a\ge0$. As in (22) the first test is
$$
 \frac{\cos\phi+y\sin\phi}{1+y^2}\le c+a/y+\sum w f_i(p^2 y)\qquad(y>0).
$$

**Between spectral nodes.** Put $D(y)$ equal to $y$ times the difference of right and left sides. In the interpolation proof of Section 10 take
$$
 M_*=2+\sum w C_i,\qquad (C_0,C_1,C_2,C_3)=(2,20,3,36).
$$
For $f=G_b$, $b=0,1$, the expression $y(d^2/dy^2)[y f(p^2y)]$ equals
$$
 [-(3+12b)u^2+(1+12b)u^3-2bu^4]e^{-u}.
$$
The bound $\max_{u\ge0}u^j e^{-u}=(j/e)^j$ gives the last two constants. These derivatives are nonpositive for $u\le1/16$. Consequently $D''\le M_*/b$ on every octave $[b,2b]$ between $2^{-8}$ and $2^{20}$ and $D''\le M_*$ on $[2^{-16},2^{-8}]$. The test $D(y)/y\ge M_*/(8\cdot256^2)$ at the shared 7424 nodes covers each secant error as in Section 10.

For $y\le2^{-16}$ use $J\ge0$, $L\ge1-u$, $G_0\ge1-u^2/2$ and $G_1\ge1-5u^2/2$. The last two follow by integrating $G_0'=-uL$ and using $G_1=G_0-2u^2L$. Evaluate each decreasing lower bound at $y=2^{-16}$ and compare with $\cos\phi+2^{-16}\sin\phi$. For $u\ge64$ the possibly negative $J,G_1$ are bounded below by $-10^{-15}$ since $2u^2 e^{-u}\le8192e^{-64}$. This applies in particular for $y\ge2^{20}$, where the projection is at most $2^{-20}$. All lower enclosures of the kernels use integer arithmetic, multiplying negative coefficients by upper enclosures of the exponential.

**Frequency and perimeter.** Upon spectral averaging, the projected left side is at least $(1-(m-j)^2/(2\cdot1024^2))|F_\Omega|$. On a candidate frequency interval $[v_0,v_1]$ and a perimeter interval $[r_0,r_1]$ use (E1) and $\mathbb E(1/y)\le x^2/6$. Bound the $T,U$ terms using $z=p/v_0$ and bound $(z/r)^2$ below by $(p/(v_1r_1))^2$. The remaining terms form a convex function of $1/x$, a sum of a constant, a linear term and nonnegative multiples of $x^{-2}$ and $x^2$. The larger of its two endpoint values is an upper bound. The verifier requires the resulting total to be strictly less than the angular prefactor times $B(r_0v_0)$. The disk lower bound truncates the ratio of positive series at index 64 as in Section 10, with denominator $10^{30}$ during the recurrence. Every operation in the remaining comparison is rational, including the upper enclosures of the exponentials in $T,U$. A row is bisected in $x$ until the two perimeter intervals $[1.06,1.07]$ and $[1.07,1.12]$ both pass. Strict positivity is required after rounding the gap down in units of $10^{-15}$.

The [verification output](verify_heat_extra-output.txt) gives the margins and counts. The exploratory search program (ancillary file `search_heat_extra.py` omitted) uses floating-point linear programming only to find candidate rows. No numerical optimizer is used by the verifier.

## 5. Remaining ranges of the theorem

For $r\ge1.12$ use Theorem 4. For $1.06\le r\le1.12$ and $x<2.4$, the frequency satisfies $\omega<(2.4\cdot1.12)^2<29/4$, so Appendix A applies. For $x>40$, $k(r-1)=xr(r-1)>40\cdot1.06\cdot0.06>5/2$, covered by Theorem 3. The finite comparison handles both endpoints, proving the theorem.
