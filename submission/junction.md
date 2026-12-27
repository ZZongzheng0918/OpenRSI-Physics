# Orders of contact with a supporting line

Zongzheng Zhang, Tsinghua University  
Further research on [PC-90962](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605)

We use the notation and results of [Straight sides](flats.md) and
[the extremal-section appendix](extremal.md). In particular $\Omega$
maximizes the modulus at a fixed positive frequency among convex
sections of area $\pi$. The outward normal is $n$, $q=-\partial_n u$,
$J=\operatorname{Re}(e^{i\theta}q^2)$, and $C>0$ is the area multiplier.
The **turning support** is the complement in the boundary of the relative
interiors of all maximal straight sides. It is the support of the
turning measure. On it $J=C$. By (E9), the integral of $J-C$ along
any arc with both endpoints in this support is zero, since every
intervening open straight segment contributes zero.

**Theorem 1.** At no point of the turning support can the graph above
the tangent line satisfy $f(x)=O(|x|^m)$ for every integer $m>0$.
This conclusion needs no smoothness hypothesis on the junction and
allows other straight segments to accumulate there. In particular,
a maximizer with $C^\infty$ boundary near an endpoint of a straight
segment is impossible.

**Theorem 2.** Suppose a maximal straight side meets an open boundary
arc with $J=C$ throughout. Let $x>0$ be arclength measured on either
side of their junction. Write $\Phi(x)$ for the total turn on the
arc up to that distance. Then for some integer $l\ge0$ and $\gamma>0$,
$$
 \begin{split}
  \Phi(x)&=\gamma x^{2l+1/2}+o(x^{2l+1/2}),\\
  (J_{\rm flat}(x)-C)/(2C)&=\gamma x^{2l+1/2}+o(x^{2l+1/2}).
 \end{split}                                                    \tag{J1}
$$
In particular, if the square root coefficient in (F14) is zero the
turn is $O(x^{5/2})$. These are necessary conditions. We have not
excluded the orders in (J1).

## 1. A local half-plane representation

Suppose the hypothesis on $f$ in Theorem 1 holds at the origin.
Rotate so that the section lies in $y>0$. Its local graph $y=f(s)$
is convex and $C^1$, with $f(0)=f'(0)=0$. By convexity
$|f'(s)|\le f(2s)/|s|$ for small nonzero $s$, so $f'$ also vanishes
faster than every power. At least one side bends arbitrarily close
to zero. Choose the sign of the horizontal coordinate so that
positive abscissas in the turning support accumulate at zero.

Write $L=-\Delta+i\omega$. The zero extension $u_0$ to the upper
half plane satisfies $Lu_0={\bf1}_\Omega-q\,dS$ there in distributions,
by the Dirichlet condition and Green's identity. Take
$p(y)=(1-e^{-\sqrt{i\omega}\,y})/(i\omega)$, so $Lp=1$ and $p(0)=0$.
Cut off $u_0-p$ by a smooth compactly supported function equal to one
near zero and even in $y$, then extend oddly across $y=0$.
The resulting compactly supported function has no extra line source
on $y=0$, by the zero trace and matching normal derivatives, or by
testing against the odd part of a smooth test function.

For clarity, a fundamental solution at squared distance $T$ is
$G(T)=a(T)\log T+b(T)$, with entire series given by
$$
 a_0=-1/(4\pi),\quad b_0=0,\qquad
 a_j=\frac{i\omega a_{j-1}}{4j^2},\qquad
 b_j=\frac{i\omega b_{j-1}}{4j^2}-\frac{2a_j}{j}\quad(j\ge1).
$$
Indeed $\Delta G=4(TG''+G')$ off zero and the first logarithm has
unit source for $-\Delta$. The recursions give absolute convergence
on every bounded set. Convolution of $G$ with $L$ applied to a
compactly supported distribution recovers that distribution.

Choose $\delta>0$ sufficiently small. Near zero the solution equals
an analytic function (including $p$) minus the potentials from
the following two sources and their opposite images across $y=0$.
The kernel for a source at $(s,z)$ is
$$
 K(x,y;s,z)=G((x-s)^2+(y-z)^2)-G((x-s)^2+(y+z)^2).
$$
The two positive-sign source conventions before subtraction are

* $q(s,f(s))\sqrt{1+f'(s)^2}\,ds$ at $z=f(s)$, $|s|<\delta$,
* $ds\,dz$ on $|s|<\delta$, $0<z<f(s)$.

The first density may of course be complex. Portions on $f=0$
contribute zero. The sources omitted from these lists, including
derivatives of the cutoff, are a fixed positive distance away, hence
give real analytic terms by the displayed fundamental solution.
The analytic function vanishes on $y=0$ by odd reflection of the
potentials and $p(0)=0$.

The derivative in $y$ of $K$ at height zero has the form
$$
 {\cal P}(x-s,z)=-4zG'(T)=\frac{z}{\pi T}
                 +z\{a_*(T)\log T+b_*(T)\},
 \quad T=(x-s)^2+z^2,                                         \tag{J2}
$$
with entire $a_*,b_*$. Define $q_j$ by taking the coefficient of
$x^j$ in the normal derivative of the analytic function and subtracting
the integrals of the same coefficient of (J2) for the two sources.
These are formal coefficients. No analytic continuation of $u$
across the boundary at the origin is presumed.

## 2. Why the formal series obeys the boundary equation

Let $d>0$ be small and $0\le x\le d$. For each integer $N\ge1$,
put $h=d^{N+5}$. The segment $(x,h)$ lies in the domain for
sufficiently small $d$. Uniformly on it,
$$
 u_y(x,h)=\sum_{j=0}^N q_j x^j+O_N(d^{N+1}),\qquad
 u_x(x,h)=O_N(d^{N+1}),\qquad u(x,h)=O(h).                     \tag{J3}
$$
Here is a justification that avoids taking arbitrarily many
derivatives of a rough trace.

* The gradient is bounded and continuous up to the wall by (F5),
  the continuity of the boundary angle and conformal derivative in
  the straight-side note, and the disk estimates for $U$. This
  proves the bound for $u$. For $|s|\le2d$ both sources have
  $0\le z\le h/2$ for small $d$. Image cancellation and the bound
  $O(h^{-2})$ for second derivatives of the fundamental solution at
  distances at least $h/2$ in the local region give
  $|\nabla K|\le K_0 z/h^2$. The integrals here are smaller than
  any fixed power of $d$, since $N$ is fixed and $f$ vanishes to
  all orders.
* For $|s|>2d$, replacing height $h$ by zero in both derivatives
  costs $O(h d^{-2})$ in total. The horizontal derivative at zero
  vanishes. To expand (J2), on the complex circle $|x|=3|s|/4$
  factor $T=(|s|-\operatorname{sgn}(s)x+iz)
           (|s|-\operatorname{sgn}(s)x-iz)$ and sum the two logarithms
  on the right half plane. We may take $z\le f(s)\le |s|$. Thus
  $|{\cal P}|\le K_0 z |s|^{-2}$. Cauchy's formula bounds the
  remainder through degree $N$ by
  $K_N d^{N+1}z |s|^{-N-3}$, integrable with the stated order.
  The coefficient integrals are absolutely convergent. Restoring
  $|s|\le2d$ in these finitely many coefficients also costs less
  than any fixed power. The analytic part is handled by ordinary
  Taylor expansion.

In particular $q_0=q(0,0)$ by continuity. Consider the complex
vector field
$$
 {\bf S}=(2u_xu_y,\ u_y^2-u_x^2+2u-i\omega u^2).
$$
Its divergence is $2u_y(\Delta u+1-i\omega u)=0$ and its outward
normal component on the graph is $n_y q^2$. These formulas are
bilinear, with no conjugation. Integrate on the region between the
graph and height $h$ over $[0,d]$. One may first raise the bottom
graph by a small positive amount and pass to the limit by continuity.
The vertical sides cost $O(h)$. Consequently for $d$ belonging to
the projected turning support,
$$
 \int_0^d\operatorname{Re}(e^{i\theta}S_y(x,h))\,dx
 =\int_0^d J(x,f(x))\,dx+O(h)=Cd+O(h).
$$
Here $S_y$ denotes the vertical component. For the last equality
use the zero arclength integral of $J-C$ and
$ds_{\rm arc}/dx-1=O(f'(x)^2)$, smaller than every power.
Substitute (J3) and let $d$ tend to zero through these support
points. Any first nonzero coefficient of degree at most $N$ in
the projected square minus $C$ would survive integration as a
nonzero leading power. Thus for every $n\ge1$,
$$
 \operatorname{Re}(e^{i\theta}q_0^2)=C,\qquad
 \operatorname{Re}\left(e^{i\theta}\sum_{j=0}^n q_jq_{n-j}\right)=0 .
                                                               \tag{J4}
$$

## 3. Concentration of the high coefficients

Put $M_n=\int_{-\delta}^{\delta} f(s)|s|^{-n-2}\,ds$.
These numbers are finite and positive, and $M_n^{1/n}\to\infty$.
Indeed there is positive mass arbitrarily close to zero. In
particular the probability weights $f(s)|s|^{-n-2}\,ds/M_n$ concentrate
at zero. We prove for a fixed $K_0$ that
$$
 |q_n|\le K_0(n+1)M_n,\qquad
 q_n=-\frac{n+1}{\pi}M_n(q_0+o(1))\quad\text{for even }n\to\infty .
                                                               \tag{J5}
$$
The analytic part has at most geometric growth. For the second
part of (J2) use the same factorization on $|x|=|s| n/(n+1)$.
Each factor has real part at least $|s|/(n+1)$. The coefficient
bound is
$$
 K_0 z |s|^{-n}(1+|\log |s||+\log(n+1)),
$$
uniformly $o((n+1)z |s|^{-n-2})$ as $n$ tends to infinity.
For the first part, the exact coefficient is
$$
 \frac{\operatorname{sgn}(s)^n}{\pi |s|^{n+1}}
 (1+v^2)^{-(n+1)/2}\sin((n+1)\arctan v),
 \qquad v=z/|s|.
$$
This follows by partial fractions. Its absolute value is at most
$(n+1)z/(\pi |s|^{n+2})$. Thus the strip source is negligible,
since integrating $z$ up to $f(s)$ supplies an extra factor $f(s)/2$
relative to the boundary weight, tending to zero in weighted mean.

On the graph, $n f(s)/|s|$ tends to zero in probability for the
above weights. To prove this fix $\epsilon,L>0$. On each side
choose a small interval on which $L|f'|\le\epsilon/2$. On the set
there where $n f(s)/|s|\ge\epsilon$ we have
$$
 f((1-L/n)s)\ge f(s)/2\qquad(n>L).
$$
Changing variables to $(1-L/n)s$ bounds its weight by
$2(1-L/n)^{n+1}$. The complement of the small intervals has weight
tending to zero. Take the upper limit and then let $L$ grow.
For even $n$, the ratio of the exact coefficient to its positive
bound therefore tends to one in probability. It is bounded in
absolute value by one. The graph density tends to $q_0$ at zero,
proving (J5) including the minus sign from the representation.

## 4. Even moments and the quadratic convolution

Choose successively larger even $n$ at which
$R_n=M_n^{1/n}\exp(1/\sqrt n)$ sets a new record among positive
even indices. Then for all $0\le j\le n$,
$$
 M_j\le K R_n^j e^{-\sqrt j}.
$$
For positive even $j$ this is the record property. Absorb $M_0$
in $K$. For odd $j$ use $M_j\le\sqrt{M_{j-1}M_{j+1}}$ and
$(\sqrt{j-1}+\sqrt{j+1})/2\ge\sqrt j-1$. It follows that
$$
 \frac{M_j M_{n-j}}{M_n}
 \le K^2\exp\{-(2-\sqrt2)\sqrt{\min(j,n-j)}\}.
$$
Indeed for $j\le n/2$, $\sqrt n-\sqrt{n-j}\le(\sqrt2-1)\sqrt j$.
For fixed $j>0$ the ratio tends to zero, since $M_{n-j}/M_n$
is the weighted mean of $|s|^j$. The estimate in (J5) and dominated
convergence on $1\le j\le n/2$, then symmetry, imply
$$
 \frac1{(n+1)M_n}\sum_{j=1}^{n-1}|q_jq_{n-j}|\longrightarrow0 .
$$
The summable majorant is a constant times
$(j+1)e^{-(2-\sqrt2)\sqrt j}$. But the projected two end terms
in (J4) divided by $(n+1)M_n$ tend to $-2C/\pi\ne0$. This
contradiction proves Theorem 1. Smoothness through an endpoint
of a straight side would force every derivative of its graph
at that point to vanish, giving the stated corollary.

## 5. Successive expansions at a straight side

Use the local coordinates of §5 of [Straight sides](flats.md).
The positive real axis is the straight side, the negative axis the arc
on which $J=C$. For the upper half disk put
$$
 \mathcal L(w)=\log F'(e^{iw})-\log F'(1)+iw,\qquad
 h(t)=\tfrac12\log(H(t)/H(0)),\quad
 H=\operatorname{Re}(e^{i\theta}(Q^*)^2).
$$
Here $H(0)=CA(0)^2>0$ and $A=|F'|$ on the circle.
The imaginary part of $\mathcal L$ is zero on the positive axis.
On the negative axis the real part is $h$, and the imaginary
part is minus the accumulated turn from zero. Fix $0<\beta<1/2$.
By that section $h$ is locally $C^{1,\beta}$ on both sides together.

Whenever $h$ is $C^{m,\beta}$, $m\ge1$, the paired Cauchy
integral calculation there, applied to $h$ minus its Taylor
polynomial $P_m$ at zero, gives uniformly up to the boundary
$$
 \mathcal L(w)=P_m(w)+\sum_{j=0}^{m-1} b_j w^{j+1/2}
                  +O(|w|^{m+\beta}),\qquad b_j\in\mathbb R .
                                                               \tag{J6}
$$
The square root is positive on the positive real axis. This
calculation uses regularity of $h$ alone once the mixed boundary
conditions are in place. The coefficients at previous orders agree
by uniqueness of the expansion on the positive axis.

If any $b_j$ is nonzero let $j$ be the first such index. For $t>0$,
$$
 \operatorname{Im}\mathcal L(-t)\sim(-1)^j b_j t^{j+1/2},\qquad
 \log(J(t)/C)=2(h(t)-\operatorname{Re}\mathcal L(t))
                     \sim-2b_jt^{j+1/2}.
$$
Here $J(t)$ in the second formula is on the straight side. A negative
sign of $J-C$ there throughout a short initial interval would
contradict (E10) with the convex weight $(\epsilon-x)_+$ in
arclength from this endpoint. Hence $b_j<0$. The nonpositive
imaginary part on the negative axis forces $j$ even. Since
$x\sim A(0)t$ on both sides, (J1) holds with
$\gamma=-b_j/A(0)^{j+1/2}$.

## 6. The bootstrap when all current coefficients vanish

If the half powers in (J6) vanish, write $R=\mathcal L-P_m$. On a
fixed half annulus $1/4<|z|<4$, $\operatorname{Im}z\ge0$,
the analytic functions $r^{-m-\beta}R(rz)$ are uniformly bounded
for small $r>0$. They have uniformly bounded $C^{m,\beta}$ norms
on the smaller closed half annulus $1/2\le |z|\le2$.

Indeed use interior Cauchy estimates away from the real axis.
At the positive axis use Schwarz reflection since the imaginary
part is zero. On the negative axis the real data
$r^{-m-\beta}(h(rt)-P_m(rt))$ have bounded $C^{m,\beta}$ norms
by Taylor's formula applied also to their derivatives. Localize
the data by a fixed smooth cutoff and subtract their Cauchy integral,
rotated as needed for this half plane. Its $C^{m,\beta}$ bound
follows from the $C^{0,\beta}$ estimate in the straight-side note
by integration by parts through $m$ derivatives. The remainder
reflects across this axis by zero real part. A fixed finite cover
gives the half-annulus assertion.

Scaling back gives $|\partial^j R(w)|\le K |w|^{m+\beta-j}$
through order $m$. The derivatives extend by zero at the origin.
The top derivatives are Hölder there and across scales. For radii
within a factor two use a common rescaled half annulus, and for
the other pairs use that their distance is at least half the
larger radius. Thus $\mathcal L$ and $\rho=|F'|^2$ are locally
$C^{m,\beta}$ up to the boundary in their respective coordinates.
The local Dirichlet Schauder estimates for
$-\Delta U=\rho(1-i\omega U)$ with zero data, iterated as needed,
give $U\in C^{m+2,\beta}$. Consequently $Q^*$ and $h$ are
$C^{m+1,\beta}$, justifying the next step of (J6).

If no first nonzero half power ever occurred, for each $m$ the
turn on the adjoining arc would be $O(x^{m+\beta})$, possibly
on a neighborhood depending on $m$. Integrating the tangent gives
a graph vanishing faster than every power on that side, with the
other side straight. The endpoint lies in the turning support.
This contradicts Theorem 1 and proves Theorem 2.

Theorem 1 alone does not preclude accumulation of straight sides
with a finite order of contact. Theorem 2 requires the adjoining
arc condition. Neither theorem by itself rules out the square
root junction or proves the unrestricted comparison.
