# Explicit global comparison

## 9. An explicit comparison away from the disk

**Theorem 3.** Put $r=P/(2\pi)=1+d$ and $x=k/r$. Each of
$$
 r\ge R_0,\qquad k(r-1)\ge 49/20
$$
implies $|Q_\Omega|<|Q_B|$ at every positive frequency satisfying it. Here $R_0=117/100$. Neither a regularity nor a symmetry assumption is imposed on the convex section.

The main issue is intermediate $x$. We first derive two constraints on the spectral distribution of *every* convex section. These constraints capture the loss of area when a Brownian path must fit inside the section. A list of scalar inequalities then suffices for a continuum of shapes, phases and frequencies. The number of shapes or Dirichlet eigenvalues used as input to the certificate is zero.

Take the positive Dirichlet Laplacian with an orthonormal eigenbasis $\varphi_j$ and eigenvalues $\lambda_j$. In this part write $\mathbb E$ for expectation with weights $|\int_\Omega\varphi_j|^2/\pi$. These sum to one by Parseval. With $y=\lambda_j/k^2$, put
$$
 F_\Omega(k)=i k^2 Q_\Omega/\pi=\mathbb E\frac{1+i y}{1+y^2},
 \qquad H(t)=\mathbb E e^{-t\lambda_j}.
$$
The latter is heat content divided by area. We use the planar Makai bound as in [1], so that $\mathbb E(1/y)\le x^2/6$ [2].

**Heat lemma.** For $s>0$,
$$
 H(s^2)\le 1-\frac{4r}{\sqrt\pi}\,s+2\log(2)\,r^2 s^2,\qquad
 \frac{d^2}{ds^2}H(s^2)\ge0 . \tag{18}
$$

To see this, let $K$ be the convex hull of a Brownian path starting at zero, run to time one with generator $\Delta$. Write $\mathbf E$ for path expectation. With $D=\overline\Omega$, put
$$
 D_s=\{p:p+sK\subset D\},\qquad A(s)=|D_s|.
$$
Convexity of $D$ allows replacing the path by its hull. Brownian scaling and integration over starting points give $H(s^2)=\mathbf E A(s)/\pi$. The heat survival representation follows by solving the killed heat equation with initial value one. After a first boundary hit, immediate crossing of a supporting line follows from the strong Markov property. A hit exactly at the terminal time has probability zero.

First take $D$ a polygon. Its line constraints with unit outer normals $n_i$ and offsets $b_i$ change to offsets $b_i-s h_K(n_i)$, where $h_K(n)=\max_{p\in K}p\cdot n$. Until extinction this gives continuous piecewise quadratic area with derivative
$$
 A'(s)=-\sum_i \ell_i(s)h_K(n_i)=-\int h_{D_s}\,dS_K .
$$
Here $\ell_i$ is the current edge length, zero for an inactive edge, and $S_K$ is boundary length pushed to outer normals. The first equality sums swept strips. Lengths are continuous at changes of active constraints while the section has interior. The second is symmetry of mixed area. Indeed for polygons, expansion of $|U+tV|$ by a common refinement of the normal directions gives a quadratic, whose linear coefficient can be read by sweeping strips at $U$ or, by homogeneity, at $V$. Approximation by polygons gives the general identity. Since $0\in K$, the sets are nested, and this derivative is nonpositive and nondecreasing. Extension by zero after extinction preserves convexity. The square root of $A$ is concave before extinction by Minkowski interpolation and Brunn--Minkowski. Its tangent at zero gives, even after extinction,
$$
 A(s)\le\pi(1-s M)^2,\qquad M=\frac{1}{2\pi}\int h_K(n)\,dS_D(n).
$$
For general $D$ take decreasing circumscribed polygons. Areas of the erosions converge by continuity of measure, and the mixed areas converge by the support-function formula with $S_K$ fixed. This proves both geometric assertions in the limit (before normalization the tangent bound is $(\sqrt{|D|}-s\int h_K\,dS_D/(2\sqrt{|D|}))^2$).

By reflection $\mathbf E h_K(n)=2/\sqrt\pi$ and $\mathbf E h_K(n)^2=2$. The nontrivial improvement over the second moment of a single support is
$$
 \mathbf E M=2r/\sqrt\pi,\qquad \mathbf E M^2\le 2\log(2)\,r^2. \tag{19}
$$
Indeed $C(n\cdot m)=\mathbf E[h_K(n)h_K(m)]$ is convex as a function of the scalar product. Sample at finitely many times using standardized independent Gaussian increments. Each support is the same convex function $f$ of one list of increments, a maximum of linear functions including zero. For lists $X,Y$ with standard marginals and cross covariance $a I$, smooth the maximum by $\epsilon\log\sum_j\exp(L_j/\epsilon)$ for those linear functions. For $-1<a<1$ the joint density obeys $\partial_a p=\sum_j\partial_{X_j}\partial_{Y_j}p$, by direct Gaussian differentiation. Integration by parts gives
$$
 \frac{d^2}{da^2}\mathbf E[f(X)f(Y)]
   =\mathbf E\,\mathrm{tr}(\nabla^2 f(X)\nabla^2 f(Y))\ge0.
$$
The Hessians are positive semidefinite. The smoothed functions have at most linear growth and bounded derivatives of positive orders for fixed smoothing. Continuity at the endpoints follows from coupling $Y=aX+\sqrt{1-a^2}Z$ for independent $Z$. Remove smoothing, then take dense nested samples using path continuity and the integrable squared maximum. Thus $C$ lies below its endpoint chord. As $\int n\,dS_D(n)=0$, averaging the chord gives $(C(1)+C(-1))/2$.

For completeness $C(-1)=4\log 2-2$. Let $U,V$ be the positive and negative maxima of a one-dimensional coordinate up to an independent exponential time of mean one. Scaling gives $\mathbf E UV=C(-1)$. For $a,b>0$, the chance of crossing the upper endpoint $a$ is $e^{-a}$ and that of crossing either endpoint of $(-b,a)$ is $(\sinh a+\sinh b)/\sinh(a+b)$, by solving $f''=f$ with boundary value one. Inclusion-exclusion and integration of the joint tail along $u=a+b$ yield
$$
 \mathbf E UV=2\int_0^\infty(1-e^{-u}-\tanh(u/2))\,du
             =4\log 2-2.
$$
This proves (19), hence (18) by the tangent estimate and convexity. Termwise heat differentiation is valid at every positive time.

## 10. From the heat bounds to a certificate

For any $p>0$ put $u=p^2 y$, $L(u)=e^{-u}$ and $J(u)=(u/2-u^2)e^{-u}$. Equation (18) implies
$$
 \mathbb E L(u)\le 1-2.25675\,p/x+1.387\,p^2/x^2,\qquad
 \mathbb E J(u)\le0. \tag{20}
$$
For the latter multiply the second derivative by $-s^2/4$ at $s=p/k$. The constants follow from $\pi<3.1416$ and $\log 2<0.6935$.

Write $B(k)=|F_B(k)|$. The disk expansion in §3, or [1, §5], yields
$$
 B(k)^2=\frac{\sum_{j\ge0}w_j j/(j+1)}{\sum_{j\ge0}w_j},
 \qquad w_j=\frac{(k/2)^{4j}}{(j!)^2(2j)!}.
$$
Indeed take the squared moduli in $I_2(z)/I_0(z)$ and shift the numerator index by one. Truncating both sums at the same index gives a lower bound. The ratio is increasing in $k$ by the positive covariance of $j$ and $j/(j+1)$.

**Finite comparison.** The certificate proves
$$
 |F_\Omega(k)| < B(\min(R_0 x,x+2)) \qquad (1\le x\le36). \tag{21}
$$
This suffices if $r\ge R_0$ or $kd\ge 49/20$. In the second case with $r<R_0$, $k-x=kd/r>2$.

Let $t=\tan(\arg(F_\Omega)/2)\in[0,1]$. A row of [stronger.json](stronger.json) is $[l,h,j,m,[c,a,\mathrm{pairs}]]$. It applies to the rectangle
$$
 l/1000\le x\le h/1000,\qquad j/1024\le t\le m/1024.
$$
Divide $c,a$ and each weight by $10^7$ in the following formulas. A pair $(b,w)$ assigns weight $w$ to $L(p^2 y)$ for $b>0$, or $J(p^2 y)$ for $b<0$, with $p=|b|/100$. Denote these weights by $A_p,B_p$ respectively, including zero for absent weights. All rescaled coefficients are nonnegative. At the central angle $\phi=2\arctan((j+m)/2048)$ we check for all $y>0$
$$
 \frac{\cos\phi+y\sin\phi}{1+y^2}\le
 c+\frac a y+\sum_p[A_p L(p^2 y)+B_p J(p^2 y)]. \tag{22}
$$
Consequently
$$
 \begin{aligned}
 \left(1-\tfrac12((m-j)/1024)^2\right)|F_\Omega|&
 \le\operatorname{Re}(e^{-i\phi}F_\Omega)\le U(x),\\
 U(x)&=c+a x^2/6+\sum_p A_p(1-2.25675\,p/x+1.387\,p^2/x^2).
 \end{aligned}
$$
Here we used $|2\arctan t-\phi|\le(m-j)/1024$ and (20). On each bisected $x$ interval we compare the maximum of $U$ at the two endpoints (convexity in $1/x$) with the angular prefactor times the disk lower bound at the left endpoint, truncating at 64. This proves (21) once the rectangles cover the stated range.

**Continuous spectral check.** Multiply the right side minus the left side in (22) by $y$ and call the difference $D(y)$. Write
$$
 N=256,\qquad M_*=2+2\sum_p A_p+20\sum_p B_p .
$$
On each octave $[b,2b]$ from $2^{-8}$ through $2^{20}$ we have $D''\le M_*/b$. In fact the absolute second derivative of $y/(1-iy)$ is at most $2/(1+y^2)^{3/2}$. For $yL$ and $yJ$ the second derivatives multiplied by $y$ are, respectively,
$$
 (u^2-2u)e^{-u},\qquad (u-8u^2+13u^3/2-u^4)e^{-u}.
$$
Their absolute values are bounded by 2 and 20, using $\max u^j e^{-u}=(j/e)^j$. The constant and inverse terms give zero after multiplication and two differentiations. We check $D(y)/y\ge M_*/(8N^2)$ at the $N+1$ equally spaced nodes on each octave. The error below the secant is at most $M_* b/(8N^2)$ by the second derivative bound. On $[2^{-16},2^{-8}]$ use step $2^{-16}$. Now $p\le4$, $u\le1/16$, the $yL$ second derivative is nonpositive, and the $yJ$ second derivative is at most $p^2\le16$. Thus $D''\le M_*$, and the same nodal test suffices since $2^{-16}=1/N^2$.

Below the first node use $L\ge1-16y$, $J\ge0$, $a/y\ge a\,2^{16}$ and bound the projection by $\cos\phi+2^{-16}\sin\phi$. Above $2^{20}$ the projection is at most $2^{-20}$, and $u\ge64$ implies $J\ge-10^{-15}$ by $64^2 e^{-64}<10^{-15}$. The verifier checks both tails.

All exponential bounds in [verify_stronger.py](verify_stronger.py) use integer rounding with denominator $10^{15}$. For $u<64$ it brackets $\exp(-u/128)$ by Taylor sums of orders 15 and 16 and squares seven times with outward rounding. For $u\ge64$ it uses the preceding tail bounds. The angle has rational sine and cosine. The disk recurrence uses integer lower and upper bounds with denominator $10^{30}$ before taking the final square root. The code checks coverage and the inequalities directly. The floating point optimizer search_stronger.py (ancillary file `search_stronger.py` omitted) only supplied candidate weights. The [verification record](verify_stronger-output.txt) covers 85 rectangles, 7424 spectral nodes per rectangle, and 581 accepted frequency subintervals across the rectangles.

## 11. The two tails of the comparison

For $0<x\le1$, either hypothesis of Theorem 3 implies $r\ge R_0$ since $kd=x r(r-1)$. By the triangle inequality, Jensen applied to $t/\sqrt{1+t^2}$ and the Makai bound as in [1],
$$
 |F_\Omega|^2\le \frac{x^4}{36+x^4}
 <\frac{R_0^4 x^4}{64+2R_0^4 x^4}\le B(k)^2,
$$
using $35R_0^4>64$ and retaining the first two weights.

Suppose $x\ge36$. Write $\delta$ for wall distance, $\mu=-\Delta\delta$ and $P(t)$ for the perimeter of $\{\delta>t\}$, extended by zero at extinction. As in §7 and [1], the distribution of $\delta$ under $\mu/P$ has survival function $P(t)/P$. This latter function minus $(1-rt)_+$ changes sign only from nonnegative to nonpositive. Indeed $P(t)$ is concave until extinction by Minkowski interpolation and monotonicity and additivity of perimeter. The inradius is at most $1/r$ by integrating the chord to extinction and using the area. The two survival functions have equal integral $1/(2r)$. Integrating their difference against a decreasing exponential gives a nonnegative result. Integration by parts therefore gives
$$
 P^{-1}\int e^{-\alpha\delta}\,d\mu\le r\int_0^{1/r} e^{-\alpha t}\,dt\le r/\alpha .
$$
By the identity in §7 with $\alpha=k/\sqrt2$,
$$
 |F_\Omega|\le |1-2r/z|+\frac{2\sqrt2}{x^2}
 \le 1-\frac{\sqrt2}x+\frac{3.88}{x^2}.
$$
Here $\sqrt{a^2+b^2}\le a+b^2/(2a)$ with $a=1-\sqrt2/x$, $b=\sqrt2/x$.

For the disk let $D=z I_1(z)/I_0(z)$ and $W=D-z+1/2$. The radial energy identity gives $\operatorname{Re}D\ge0$ and integration of the radial equation gives $|D|\le k^2/2$ since $|v_0|\le1$. The Bessel equation gives
$$
 kD'=ik^2-D^2,\qquad kW'=-(D+z-1/2)W-1/4 .
$$
In the second equation the integrating factor from $s$ to $k$ in the solution formula has modulus at most $\sqrt{k/s}\exp(-(k-s)/\sqrt2)$. Starting at $k/2$ gives
$$
 |W(k)|\le \sqrt2 e^{-k/(2\sqrt2)}(k^2/8+k/2+1/2)+1/k<0.03
 \qquad(k\ge36).
$$
Both terms decrease there. The last inequality follows already from $e^{36/(2\sqrt2)}>300000$ by the exponential series. Thus
$$
 B(k)=|(1-1/z)^2-2W/z^2|\ge 1-\sqrt2/k+0.94/k^2 .
$$
Strict comparison follows if $\sqrt2 kd>3.88 r^2-0.94$. For $r\le1.064$ this follows from $kd\ge 49/20$. For $r\ge1.064$, $kd\ge36r(r-1)$ suffices by substitution at $1.064$ and differentiation. This completes Theorem 3.

2. I. Fragalà, F. Gazzola and J. Lamboley, [Sharp bounds for the p-torsion of convex planar domains](https://arxiv.org/abs/1112.5050v1), Theorem 1 at $p=2$, in the normalization used in [1].
