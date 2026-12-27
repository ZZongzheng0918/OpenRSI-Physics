# A perimeter comparison at inverse frequency scale

Zongzheng Zhang, Tsinghua University  
Further estimates for [PC-90962](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605)

**Theorem.** Let $\Omega$ be a bounded open convex planar section of area $\pi$, let $B$ be the unit disk and let $Q_\Omega$ be the integral of the zero-trace solution of $(-\Delta+i\omega)u=1$. Put
$$
 k=\sqrt{\omega},\qquad r=P(\Omega)/(2\pi)=1+d .
$$
Either condition
$$
                  kd\ge0.225\qquad\text{or}\qquad k^2d\ge38          \tag{IB1}
$$
implies $|Q_\Omega|<|Q_B|$. In particular, a potential counterexample of small perimeter deficit $d>0$ must have $\omega<38/d$. The theorem allows arbitrary convex sections, including polygons with any number of sides. It leaves smaller positive deficits unresolved.

Sections 1–5 prove the new high-frequency estimate. The important point is that the angular spread of nearest normals can be controlled **on average over the distance measure**. A pointwise bound alone loses a power of the deficit. Section 6 gives a separate certificate for the middle frequencies.

## 1. A disk bound and a distance identity

Write $z=k e^{i\pi/4}$, $s=z^2=i k^2$, $F=sQ_\Omega/\pi$ and denote the corresponding disk quantity by $F_B$. We use
$$
             |F_B|\ge1-\sqrt2/k+(1-0.45/k)/k^2,\qquad k\ge7.5.    \tag{IB2}
$$
Indeed, with $D=z I_1(z)/I_0(z)$ and $W=D-z+1/2$, the equations in [Section 11](global.md) give
$$
 kW'=-(2z-1+W)W-1/4,\qquad F_B=(1-1/z)^2-2W/z^2.
$$
At $k=7.5$ the [rational verifier](verify_innerband.py) checks $|W|<0.225/k$. It sums $I_0$ and $zI_1$ through $j=25$ using terms $(ik^2/4)^j/(j!)^2$ and $2j$ times those terms. The error for either sum is at most $104$ times the modulus of the first omitted $I_0$ term, by the successive ratios. On $|W|=0.225/k$ the radial derivative is strictly below the barrier derivative because $0.225(\sqrt2-2/k-0.225/k^2)>1/4$. This proves (IB2).

Let $h$ be distance to the wall, $\mu=-\Delta h$ in $\Omega$, $e=e^{-zh}$, and $R_s=(-\Delta_D+s)^{-1}$ for the Dirichlet Laplacian. By [Section 7](proof.md) and the exponential integral bound of [Section 11](global.md),
$$
 F=1-2r/z+\frac1{\pi z}\int ve\,d\mu,\qquad
 |F-(1-2r/z)|\le 2\sqrt2(r/k)^2,\qquad v=1-su .
$$
The latter estimate only uses the survival-function comparison there, which holds for every $k>0$. Since $(-\Delta+s)e=-ze\mu$ and $v-e$ has trace zero, $v=e+zR_s(e\mu)$. Hence
$$
 F=1-2r/z+\frac1{\pi z}\int e^2\,d\mu
                   +\frac1\pi\langle e\mu,R_s(e\mu)\rangle .         \tag{IB3}
$$
The pairing is bilinear. We first prove the high-frequency bound for polygons, where $\mu$ is a finite sum of bounded densities on segments and the line trace estimate after zero extension puts these loads in $H^{-1}$. The limit argument is in Section 5.

Throughout Sections 2–5 take $k\ge165$ and $0\le d\le0.0064$. By the spectral representation $\phi=\arg F\ge0$. The preceding bound on $F$ gives $\phi\le0.02$. All comparisons below project onto this direction.

## 2. Inner perimeters and local mass

Let $p(l)$ be the perimeter of $\{h>l\}$ divided by $2\pi$, and $a(l)$ its area divided by $\pi$. Up to extinction at $\rho$, the perimeter is concave, $q=-p'\ge1$ almost everywhere, and
$$
 a(l)=2\int_l^\rho p(b)\,db,\qquad p(l)^2-a(l)\le\delta=r^2-1
$$
by [the inner-parallel argument](contact.md). At differentiability points, integrating the tangent upper bound $p(l)-q(l)(b-l)$ gives $a(l)\le p(l)^2/q(l)$. In particular, for $l\le h_0=1/16<1/(2r)\le\rho$,
$$
       1\le q(l)\le1+\epsilon,\qquad \epsilon=\frac{\delta}{1-r/8}.    \tag{IB4}
$$
Under $h$, the image of $\mu$ is $-2\pi\,dp$ with total mass $2\pi r$. Replacing this image by $2\pi\,dl$ on the full positive half-line in the first integral correction in (IB3) gives $1/z^2$, of nonpositive projection. The error, multiplied by $k^2$, is bounded by
$$
             \sqrt2\,\epsilon+(2rk+\sqrt2)e^{-\sqrt2 k h_0}.         \tag{IB5}
$$

For a polygon, view $h$ on the whole plane as the minimum of the signed distances to its edge lines. This gives a concave extension. The measure $-\Delta h$ on the plane dominates the interior measure. Across an interface of two closest edges with normals separated by angle $\alpha$, its line density is the gradient jump $2\sin(\alpha/2)$. This follows by integration by parts in the finitely many regions of affinity. Vertices carry no atoms.

At almost every fixed $0<l<h_0$, write $x_i$ for vertices of the inner polygon and $I_i$ for their exterior normal arcs of lengths $\alpha_i$. These arcs partition the circle up to endpoints. Along the interface the speed of $x_i$ with respect to $l$ is $1/\cos(\alpha_i/2)$, by the two moving line equations. Thus on this layer the disintegration of $\mu/(2\pi)$ with respect to $dl$ is
$$
           M_l=\frac1{2\pi}\sum_i 2\tan(\alpha_i/2)\,\delta_{x_i}.
$$
Opposite active normals would force extinction, and changes of the active edge list only give finitely many exceptional levels. In view of (IB4), changing the weights from $\alpha_i$ to $2\tan(\alpha_i/2)$ contributes nonnegative extra mass at most $\epsilon$ after normalization.

Center the polygon so that the support function $H=r+\eta$ has vanishing first harmonics. Then $\eta$ has mean zero and
$$
 \frac1{2\pi}\int(\eta'^2-\eta^2)=\delta,\qquad
 \frac1{2\pi}\int\eta'^2\le4\delta/3,\qquad
 \|\eta\|_\infty\le\xi=\sqrt{3\delta/2}.
$$
Indeed $H''+H$ is the sum of edge lengths at the corresponding normals, by the jumps of the support derivative. Its mass is $2\pi r$ and its pairing with $H$ is twice the area, by the divergence theorem. The bounds follow from Parseval and Cauchy–Schwarz with $\sum_{|n|\ge2}(n^2-1)^{-1}=3/2$.

For $x=x_i$ and $0\le b\le b_0=1/25$, consider all active outer normals of the extended distance at points of the closed ball $\overline B(x,b)$. Each such $n$ satisfies
$$
 H(n)-x\cdot n\le l+b|n-n_x|\le l+2b
$$
for any fixed active normal $n_x$ at $x$, by comparing the two affine functions at the active point. Therefore $x\cdot n\ge m=1-\xi-h_0-2b_0>0$. The normals span an arc $J_i(b)$ of length $\Phi_i(b)<\pi$ containing $I_i$. If $n_\pm$ are the two extreme normals and $n_0$ the midpoint normal, then $x\cdot n_0\ge m$. Averaging the two displayed bounds at $n_\pm$ and using $H(n_0)-x\cdot n_0\ge l$ gives, with $\Phi=\Phi_i(b)$,
$$
    m(1-\cos(\Phi/2))\le b\Phi/2+\tfrac12\int_{J_i(b)}|\eta'| .      \tag{IB6}
$$
Here $|n_+-n_x|+|n_--n_x|\le\Phi$.

By the divergence theorem on the ball for the extended distance, at almost every radius
$$
               \mu(B(x_i,b))\le b(\Phi_i(b)+2\sin(\Phi_i(b)/2))
                              \le 2b\Phi_i(b).                     \tag{IB7}
$$
The flux of $-\nabla h$ is at most the integral of the support of the normal arc against circular directions, giving the first bound. For arbitrary radii the estimate $2\pi b$ follows from the unit gradient.

## 3. Averaging the angular spread

Use the following constants, with $d_*$ an upper bound on $d$.
$$
\begin{array}{c|ccc}
 d_* & P_* & C & D_*\\ \hline
 0.00155&1.1&5.21&38\\
 0.00640&1.8&6.00&50
\end{array}
$$
The verifier checks at the upper endpoint that
$$
 m(P_*/8-P_*^3/384)>b_0/2+\sqrt{2\pi\delta/(3P_*)},
 \qquad 2m(1/8-P_*^2/384)C>1 .
$$
By Cauchy–Schwarz in (IB6) and $1-\cos(\Phi/2)\ge\Phi^2/8-\Phi^4/384$, one has $\Phi<P_*$. Indeed $\Phi/8-\Phi^3/384$ is increasing through $\pi$. Returning to (IB6) now yields
$$
            \Phi_i(b)\le C\left(b+\frac1{|J_i(b)|}
                                   \int_{J_i(b)}|\eta'|\right).
$$
For fixed $l,b$, put $Z=(\Phi_i(b)/C-b)_+$ on $I_i$. The normalized length of $\{Z>u\}$ is at most
$$
                   \min\{1,\,8\delta/(3u^2)\}.
$$
To see this, retain only the $J_i$ from arcs with $Z>u$. Each has average of $\eta'^2$ above $u^2$. A minimal subfamily with the same union has multiplicity at most two. Indeed, among three arcs containing a common point, the two extending farthest on either side of that point cover the third, or one covers both others. Thus the length of the union is at most $2\int\eta'^2/u^2$. Integration of the distribution bound and the extra-mass estimate after (IB4) give
$$
       \int\Phi_i(b)\,dM_l(x_i)
         \le C(b+\sqrt{32\delta/3})+\pi\epsilon .                  \tag{IB8}
$$
This replaces the largest angular spread by a bound of order $b+\sqrt d$.

## 4. The quadratic correction

Put $t=kh/\sqrt2$, $\beta=\pi/8+\phi/2$, $g(t)=e^{-t}\cos(t+\beta)$. We claim
$$
 \operatorname{Re}\left(e^{-i\phi}\langle e\mu,R_s(e\mu)\rangle\right)
             \le \sqrt2\int g(t)^2 R_{k^2}\mu\,d\mu .               \tag{IB9}
$$
For each real eigenfunction let $X+iY$ be its coefficient against $e^{-i\phi/2}e\mu$. Then
$$
 \frac{\lambda(X^2-Y^2)+2k^2XY}{\lambda^2+k^4}
 \le \frac{\sqrt2}{\lambda+k^2}
       (X\cos(\pi/8)+Y\sin(\pi/8))^2 .
$$
The difference is a quadratic form of determinant zero and positive trace. Summing is justified by the $H^{-1}$ norms, and the coefficient on the right before squaring is that of $g\mu$. Finally
$\langle g\mu,R_{k^2}(g\mu)\rangle\le\int g^2 R_{k^2}\mu\,d\mu$
by symmetry and positivity of the real kernel. Equivalently, for simple $g$ apply $2ab\le a^2+b^2$ to the nonnegative symmetric matrix obtained by pairing loads restricted to parts of a partition, then pass to uniform limits using the line trace bound.

We detail an upper kernel estimate for $R_{k^2}\mu$ that retains a boundary reflection. Write
$$
 K(u)=\int_0^\infty e^{-u\cosh v}\,dv,\qquad
 H_t(u)=K(u)-K(u+2\sqrt2 t).
$$
The free kernel of $-\Delta+k^2$ is $K(k|x-y|)/(2\pi)$ by integrating the Gaussian heat kernel against $e^{-k^2\tau}d\tau$ and substituting $\tau=|x-y|e^v/(2k)$. For each edge half-plane, odd reflection of the load gives the difference of two such kernels. The half-plane solution dominates the domain solution by the weak maximum principle, and the ordering holds also on the segment traces. More explicitly, the odd load is in $H^{-1}(\mathbb R^2)$ by the line trace estimate. The free convolution is its $H^1$ solution by Fourier transformation. Its values against line loads are continuous, since the logarithmic singularity is uniformly integrable along a finite segment. The growth $K(u)=O(1+|\log u|)$ near zero follows by splitting at $\log(2/u)$ in its integral. Positivity on the half-plane follows by reflection and monotonicity. There are only finitely many half-planes.

At a point $x$ choose a closest edge. The reflected distance is at most $|x-y|+2h(x)$. Thus the half-plane kernel is bounded by $H_t(k|x-y|)/(2\pi)$. The function $H_t$ is nonnegative and decreasing by the integral representation, so the bound integrates by layers as
$$
 R_{k^2}\mu(x)\le\frac1{2\pi}\int_0^\infty[-H_t'(u)]
                                      \mu(B(x,u/k))\,du .
$$
In particular $R_{k^2}\mu\le\pi/(2k)$ by the global ball bound and $\int_0^\infty K=\pi/2$. Also $\int_0^\infty uK(u)\,du=1$. Both identities follow by integrating first in $u$. For $l<h_0$ set
$$
 J=C\sqrt{32\delta/3}+\pi\epsilon,\qquad
 A(t)=\frac2\pi\int_0^\infty H_t(u)\,du,\qquad
 T(b)=(b+1)\sqrt{\frac{\pi}{2b}}e^{-b}.
$$
By (IB7)–(IB8), and using the global bound at $u>k/25$,
$$
 \int R_{k^2}\mu\,dM_l
       \le \frac{J}{2k}A(t)+\frac{2C}{\pi k^2}
                   +\frac{1+\epsilon}{k}T(k/25).                  \tag{IB10}
$$
Indeed $\int u^2(-H_t')\le 2$ and
$\int_b^\infty u(-H_t')\le bK(b)+\int_b^\infty K\le T(b)$
since $\cosh v\ge1+v^2/2$.

The needed integrals are
$$
        \int_0^\infty g^2\,dt\le1/4,\qquad
        \int_0^\infty g^2 A(t)\,dt\le0.61/4 .                    \tag{IB11}
$$
The first integral equals $1/4+(\cos(2\beta)-\sin(2\beta))/8$. For the second, subtract from the first
$$
 \frac2\pi\int_0^\infty\frac1{\cosh v}
           \int_0^\infty e^{-(2+2\sqrt2\cosh v)t}\cos^2(t+\beta)\,dt\,dv.
$$
For $j=1,\ldots,40$ on $[(j-1)/10,j/10]$ replace $\cosh v$ by an upper bound $c$ on $\cosh(j/10)$, and $\sqrt2$ by an upper bound $U$. The integrand decreases in those parameters. The inner integral after substitution is bounded below, with $a=2+2Uc$, by
$$
           \frac1{2a}+\frac{0.692a-1.448}{2(a^2+4)}
$$
using $\cos(2\beta)>0.692$ and $\sin(2\beta)<0.724$. The verifier sums these lower rectangles using rational bounds for both exponentials in the hyperbolic cosine.

Combining (IB9)–(IB11), $dl=\sqrt2\,dt/k$, and $\mu\{h\ge h_0\}\le2\pi r$, the projected quadratic term of (IB3), multiplied by $k^2$, is bounded above by
$$
      0.305 J+\frac{2C}{\pi k}+(1+\epsilon)T(k/25)
                          +\sqrt2\pi r k e^{-\sqrt2 k/16}.         \tag{IB12}
$$

## 5. Using the high-frequency estimate

We have $|1-2r/z|\le1-\sqrt2 r/k+r^2/[k^2(1-\sqrt2 r/k)]$. With (IB2), (IB5) and (IB12) this gives
$$
 k^2(|F|-|F_B|)\le-\sqrt2 k d+a_2\sqrt d+a_1d+a_0/k ,
$$
where admissible coefficients are
$$
\begin{aligned}
 a_2&=0.305 C\sqrt{32(2+d)/3},\\
 a_1&=\frac{2+d}{1-\sqrt2 r/k}
           +(\sqrt2+0.305\pi)\frac{2+d}{1-r/8},\\
 a_0&=\frac{\sqrt2 r}{1-\sqrt2 r/k}+0.45+\frac{2C}{\pi}
       +[(2+\sqrt2\pi)rk+\sqrt2]k e^{-\sqrt2 k/16}
       +(1+\epsilon)k T(k/25).
\end{aligned}
$$
For each row of Section 3, bound all coefficients at $d=d_*$ and $k=165$. This uses monotonicity, including that the two exponential terms in $a_0$ decrease there and beyond. The verifier checks
$$
            \sqrt2>\frac{a_2}{\sqrt{D_*}}+\frac{a_1}{165}
                                      +\frac{a_0}{D_*}.
$$
Thus the comparison is strict if $k^2d\ge D_*$ in that row.

For an arbitrary convex section approximate its closure in Hausdorff distance by convex polygons normalized to area $\pi$. Their perimeters converge by the width formula. At fixed $k$ the solutions extended by zero are bounded in $H^1_0$ on a common box by the real part of the weak equation and Poincaré. Every weak limit vanishes almost everywhere off the section and belongs to its zero-trace space by Lipschitz regularity. Interior test functions eventually lie in every polygon, so the limit solves the required equation. Uniqueness gives convergence of the integrals. The upper estimate above passes to the limit with its numerical strict margin. At an endpoint $d=d_*$ one may first increase $d_*$ slightly in the estimates, as the tests for $P_*,C$ and the final margin are strict, then decrease it to the stated endpoint. The same applies to the ceiling $0.0064$ used to bound $\phi$.

## 6. The interval $7.5\le k\le200$

By [the perimeter comparison](contact.md), only $r\le1.030$ needs attention here. We show strict comparison when $r\ge1+0.225/k$. Use the same spectral probability measure as [the heat note](heat_extra.md), so that
$$
   y=\lambda/k^2,\qquad F=\mathbb E\frac{1+iy}{1+y^2}.
$$
Write $q=1/k$ and $t=r/k$ in this section. From Section 1 we can write $\operatorname{Im} F=\sqrt2\,t+v t^2$ with $-2.829\le v\le2.829$. Instead of covering all possible arguments of $F$, it suffices to cover this interval of $v$.

**Scalar rows.** In [innerband.json](innerband.json) a band is $[a,b,\text{rows}]$, with $a,b$ the endpoints in thousandths of $k$. Each row gives two endpoints in thousandths of $v$, then $\alpha,c$ and terms $[j,p,w]$. Divide $\alpha,c,w$ by $10^{11}$ and $p$ by $100$. For $j=0,1,2,3$ use, respectively,
$$
       f_j(u)=e^{-u}\{1,\ u/2-u^2,\ 1+u,\ 1+u-2u^2\}_j .
$$
The verifier proves for each row
$$
           \frac{1+\alpha y}{1+y^2}\le c+\sum w f_j(p^2 y)          \tag{IB13}
$$
from $y_0=5.78/(b/1000)^2$ rounded down to a multiple of $2^{-34}$, through infinity. This suffices by the Faber–Krahn bound in [the reciprocal-derivative note](inverse.md).

For completeness, on a cell $[m,2m]$ bound the absolute second derivative of the left side by $3/\max(1,m^3)$ using $(1-i\alpha)/(1-iy)$ and $\alpha\le1/2$. For each polynomial $P$ multiplying the exponential on the right use $p^4 e^{-u}|P-2P'+P''|$ with the absolute values of the three coefficients, upper endpoint $2p^2m$ for powers and lower endpoint $p^2m$ for the exponential. If $p^2m\ge64$ use $64$ for both, since $u^j e^{-u}$ decreases for $j\le2$ there. Sum the bounds with the weights to give $M$. On dyadic subdivisions of this cell the nodal gap must be at least $M$ times the squared subinterval length divided by eight, by the secant interpolation error. Integer bisection is on the mesh $2^{-34}$ and the final cell ends at $2^{20}$. Above that point the left side is at most $2^{-20}$ and the possibly negative kernels are at least $-10^{-15}$ using $2\cdot 64^2\cdot10^{15}<2^{64}<e^{64}$. The constant is checked to cover these tails.

**Expectations.** For a closed frequency cell with left endpoint $l$ in ordinary units, let $z=pt$ and $z_+=1.030p/l$. Use (E1) of the heat note to bound the expectations for the four types by
$$
\begin{aligned}
  &1-2.25675z+1.387z^2,\\
  &-(pq)^2/2+(T(2z_+)+U(z_+))/2,\\
  &1-1.128375z+T(z_+),\\
  &1-2.25675z+T(2z_+),
\end{aligned}
$$
where here $T(z)=1.129z(1+z^2)e^{-1/z^2}/(2+z^2)$ and $U(z)=0.847z^3 e^{-1/z^2}$. These are increasing. Thus (IB13) gives
$$
         \operatorname{Re}F+\alpha\operatorname{Im}F
                    \le C+B t+E q^2+G t^2+\text{tails}=:L,
$$
where $B,E\le0$, $G\ge0$ and the nonnegative tails are frozen at the indicated endpoint. The symbols $C,B$ now refer to scalar coefficients.

**Continuous parameters.** Put $I=\sqrt2 t+v t^2$. Since $\operatorname{Re}F\ge0$, we have $|F|^2\le(L-\alpha I)^2+I^2$. At fixed $t,q$ this bound is convex in $v$, so test its two endpoints. It decreases in $t$ on each entire band. Indeed, with $t_*=1.030\cdot1000/a$, $q_*=1000/a$, $V=2.829$ and $J_*=\sqrt2 t_*+Vt_*^2$, the verifier checks
$$
 \begin{aligned}
  &\sqrt2>2Vt_*,\quad g=C+B t_*+E q_*^2-\alpha J_*>0,\quad -B-2Gt_*>0,\\
  & g(-B-2Gt_*)>J_*(\sqrt2+2Vt_*).
 \end{aligned}
$$
These bound $L-\alpha I$ from below by $g$, its derivative from above by $B+2Gt_*$, and $I,I'$ by $J_*,\sqrt2+2Vt_*$.

Substitute $t=q+0.225q^2$. The squared lower bound in (IB2) minus the two squares is a polynomial in $q$ of degree at most eight. The verifier bounds its coefficients using rational replacements for $\sqrt2$ before squaring, rounding up in the disk subtraction and in $I$, down in the $-\alpha I$ term. All squared quantities before squaring are positive with these replacements. It evaluates a lower bound termwise by sign on each reciprocal-frequency cell and bisects the original frequency cell as needed, with the tails recomputed for each child. The accepted closed cells cover the full range without gaps.

## 7. Combining the estimates and reproduction

For $k\le7.5$, either condition of (IB1) implies $kd\ge0.182$ and [the previous comparison](contact.md) applies. On $[7.5,200]$ use Section 6 when $kd\ge0.225$. If instead $k^2d\ge38$ and $kd<0.225$, then $k>165$ and $d<0.00155$, covered by Section 5. For $k\ge200$ we can assume $kd<1.25$ by [the exit estimate](tail.md). Thus $d<0.0064$ and (IB1) implies $k^2d\ge38$. Use the first row of Section 3 for $d\le0.00155$ and the second otherwise, since $0.00155\cdot200^2>50$.

Run the [verifier](verify_innerband.py) with assertions enabled, Python 3.10 or newer, from this directory.

    python -I -B verify_innerband.py

The [run record](verify_innerband-output.txt) covers all geometry checks and 16 frequency bands. The sole imported local routines are the integer exponential and rounding routines and scale from [verify_stronger.py](verify_stronger.py). All scalar gaps are rounded down and all tails up. The optional numerical search (ancillary file `search_innerband.py` omitted) uses SciPy to produce candidate rows, with no optimizer assumptions needed by the verification.
