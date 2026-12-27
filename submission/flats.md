# Straight sides of an extremal section

Zongzheng Zhang, Tsinghua University  
Supplement for [Physics Commons PC-90962](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90962)

We use [the extremal-section appendix](extremal.md), in particular its
first variations (E8)–(E10). A section here is a bounded open convex set
of area $\pi$. At fixed $\omega>0$ suppose $\Omega$ maximizes
$|Q_\Omega|$, where $Q_\Omega=\int_\Omega u$ and
$(-\Delta+i\omega)u=1$ with zero Dirichlet data. Set
$$
 \begin{gathered}
 \theta=-\arg Q_\Omega,\quad q=-\partial_n u,\quad
 J=\operatorname{Re}(e^{i\theta}q^2),\\\quad
 C=(1+b_\Omega)|Q_\Omega|/\pi,\quad
 r=P/(2\pi),\quad x_\Omega=\omega |Q_\Omega|/\pi .
 \end{gathered}
$$
Here $P$ is perimeter and $b_\Omega=d\log x_\Omega/d\log\omega$.

**Theorem.** At every such maximum the tangent angle is absolutely
continuous in arclength. The flux has a continuous representative.
On the complement of the relative interiors of the maximal straight
segments one has $J=C$ pointwise, **including at both ends of every
segment**. On each maximal straight segment $I$ of length $L_I$,
$$
        \sup_I|J-C|+\operatorname{Var}_I(J-C)\le K L_I^2 .       \tag{F1}
$$
Here $\operatorname{Var}_I$ is total variation. A maximizer composed of
finitely many regular real analytic arcs, each analytic up to and across
its endpoints, cannot contain a straight side. Section 5 gives the more
general local junction condition (F14). For the angle condition
of the extremal-section appendix we obtain
$$
 \cos\theta(1-x_\Omega^2)
 \ge 4 r^2 C-K\sum_I L_I^5
 \ge 4 r^2 C-K' (r^2-1)^{5/3}.                               \tag{F2}
$$
In particular the error has higher order than perimeter excess as the
excess tends to zero. The proof also gives a positive variance term and
a restriction on where short straight segments can occur. The constants
can be taken uniform over maximizers for $\omega$ in any compact
subinterval of $(0,\infty)$. They are not numerical exclusion thresholds.
We do not prove that the error in (F2) can always be dropped.

## 1. Angular coordinates and a bound on the conformal derivative

Use a Riemann map $F$ from the disk to $\Omega$, with $a=F'(0)>0$ and
$F(0)$ a point of maximum conformal radius, as in
[the conformal comparison](conformal.md). We write $\zeta=e^{it}$ on
the circle. We use the boundary homeomorphism of a Riemann map to a
Jordan domain. The boundary of the maximizing section is $C^1$ by
the corner argument of the extremal-section appendix.

Set $M(z)=1+zF''(z)/F'(z)$. Convexity gives $\operatorname{Re}M>0$,
as in [the reciprocal-derivative comparison](inverse.md), §2. Thus
there is a probability measure $\nu$ on the circle with
$$
 M(z)=\int\frac{\xi+z}{\xi-z}\,d\nu(\xi),\qquad
 \log F'(z)=\log a-2\int\log(1-z/\xi)\,d\nu(\xi).               \tag{F3}
$$
These identities follow by Poisson representation of the real part,
$M(0)=1$, and integration from zero. In particular $|F'|\ge m=a/4$.
The change of the normal angle along $F(se^{it})$ has density
$\operatorname{Re}M(se^{it})$ in $t$. As $s\uparrow1$ the normals
converge uniformly to the boundary normals at $F(e^{it})$. Indeed
the inner convex domains exhaust $\Omega$ and any subsequential limit
of their normals supports $\Omega$ at the limiting point. The supporting
normal there is unique. Consequently $2\pi\nu$ is the distributional
derivative of the limiting angle. In particular $\nu$ has no atoms and
its complementary open arcs correspond to the straight segments.

We detail two boundary facts used below.

* $F'$ has bounded radial $L^p$ norms for every finite $p\ge1$. On
  a short arc of integration in $t$, split the potential in (F3) into
  a slightly larger neighborhood and the rest. The latter contribution
  to $\log|F'|$ is bounded above. For the neighborhood of mass $\eta$,
  Jensen bounds the exponential of the contribution multiplied by $p$
  by the local probability average of $|1-se^{it}/\xi|^{-2p\eta}$.
  Take $2p\eta<1$ by absence of atoms, omitting a zero mass term.
  Integration in $t$ is uniformly bounded, by comparison near a pole
  with the integrable angular power of exponent $-2p\eta$. A finite
  cover suffices. In particular radial limits in $L^2$ follow from
  Parseval. The parametrization on the circle is absolutely continuous
  with derivative $i e^{it}F'(e^{it})$ almost everywhere, by integration
  of the radial approximants. Write $A=|F'(e^{it})|$, $B=\log A$.
  Thus $ds=A\,dt$, where $s$ now denotes physical arclength. The
  boundary potential for $B$ is the real part of (F3), by convergence
  of the logarithmic kernel in angular $L^1$ and the lower bound on
  $|F'|$.
* Write $U=u\circ F$, $\rho=|F'|^2$, $v=1-i\omega U$ and $Y=\rho v$.
  Then $-\Delta U=Y$ in the disk, $|v|\le1$, and $U$ has zero boundary
  data. By the preceding integrability and the disk Dirichlet estimates,
  $U\in W^{2,p}$ for all finite $p>1$, in particular $C^{1,1/2}$ up to
  the circle. Put $Q^*=-\partial_r U$ there. We have $Q^*=A q$
  almost everywhere in boundary coordinates. One way to justify the
  trace identity is to use Green's formula first with a smooth ambient
  test on $\Omega$ and then with its pullback on the disk. The volume
  terms and Dirichlet pairings coincide by change of variables. The
  boundary measures therefore agree, which gives the formula by the
  boundary homeomorphism and $ds=A\,dt$. The trace on $\Omega$ exists
  by §3 of the extremal-section appendix.

On a complementary arc of $\operatorname{supp}\nu$, $B$ is smooth by
(F3) and
$$
   R(t):= B''(t)=2\int |e^{it}-\xi|^{-2}\,d\nu(\xi)\ge 1/2,
       \qquad |B'(t)|^2\le 2R(t)-1 .                           \tag{F4}
$$
The inequality follows by squaring the average of the cotangent of
the half angle. In particular $A$ has one-sided limits at the endpoints,
possibly infinite for the moment.

Put $H=\operatorname{Re}(e^{i\theta}(Q^*)^2)$. On such an arc the
one-sided endpoint limits of $J=H/A^2$ are at least $C$. Otherwise
the convex weight $(\epsilon-s)_+$ from the left endpoint or its
reflected version from the right would contradict (E10). This excludes
infinite endpoint limits of $A$ and bounds each endpoint value by
$\|Q^*\|_\infty/\sqrt C$. By convexity of $B$ we have the same bound
on the entire arc. Equation (E9) gives it almost everywhere on the
remainder of the circle. Hence
$$
                  m\le |F'|\le M_0:=\|Q^*\|_\infty/\sqrt C       \tag{F5}
$$
also inside the disk, by the Poisson formula for $F'$ with its $L^2$
trace. In the following $K$ denotes a finite positive constant, possibly
different at different occurrences. The estimates may use $m^{-1}$,
$M_0$, $C$, $C^{-1}$, $\omega$ and the disk regularity norms just obtained.

## 2. Two derivatives of the transformed flux on the straight portions

We prove
$$
 \begin{split}
 Q^*&\in W^{1,p}(\partial B_{\rm disk})\quad(1<p<\infty),\\
 |(Q^*)'(t)|&\le K(1+\log(2+R(t))),\qquad
 |(Q^*)''(t)|\le K\sqrt{R(t)}
                          \quad(t\notin\operatorname{supp}\nu).
 \end{split}                                                    \tag{F6}
$$
The notation $\partial B_{\rm disk}$ denotes the unit circle. These
estimates separate tangential derivatives from the possibly much larger
$B''$. The disk Green formula gives
$$
 Q^*(t)=\int_{|z|<1} {\cal P}(t,z) Y(z)\,d{\cal A}(z),\qquad
 {\cal P}(t,z)=\frac{1-|z|^2}{2\pi |e^{it}-z|^2},
$$
where $d{\cal A}$ is ordinary area. Transferring an angular derivative
to $Y$ is valid distributionally. Indeed $|\partial_{\arg z}Y|\le
K(1+|M(z)|)$ by (F3), (F5) and the gradient bound for $U$. On
$|z|=s$ the angular $L^p$ norm of $M$ is at most
$K_p (1-s)^{1/p-1}$ by (F3) and integration of the $p$th power of
the reciprocal distance. This bound is integrable in $s$, and the
angular Poisson convolution is contractive. This proves the first line.

For the pointwise estimates fix $t$ on an open complementary arc.
Write $d=|z-\zeta|$, $h=1-|z|$, $R=R(t)$ and
$\delta=\min(1/4,R^{-1/2})$. We have
$$
  |\partial_t^j {\cal P}(t,z)|\le Kd^{-1-j},\quad j=0,1,2 .
$$
Let $Y_{\rm lin}$ be the real-variable affine Taylor polynomial of
$Y$ at $\zeta$, with complex values. We claim
$$
 \begin{aligned}
 |\nabla Y(\zeta)|&\le K\sqrt R,\\
 |Y(z)-Y_{\rm lin}(z)|
     &\le K\{R d^2(1+\log(d/h))^2+d^{3/2}\},
                  \qquad d\le\delta . 
 \end{aligned} \tag{F7}
$$
In (F3) the first derivative of $\log F'$ at $\zeta$ is bounded by
$2\int|\xi-\zeta|^{-1}d\nu\le\sqrt{2R}$. For each logarithm subtract
its value and linear part at $\zeta$. When $|\xi-\zeta|\ge2d$ the
remainder is bounded by $K d^2/|\xi-\zeta|^2$. Otherwise it is bounded
by
$$
        K\frac{d^2}{|\xi-\zeta|^2}(1+\log(d/h)).
$$
Indeed the logarithm of the modulus ratio is controlled using
$h\le|\xi-z|\le3d$ and $|\log(|\xi-\zeta|/d)|$ when that distance is
small. The arguments of $1-z/\xi$ and $1-\zeta/\xi$ differ by at most
$\pi$, and the linear term costs $d/|\xi-\zeta|$. Integrating gives
a remainder bounded by $K R d^2(1+\log(d/h))$ for the logarithm.
For the exponential defining $\rho$ one may first replace the real
logarithm by its affine approximation using the mean value theorem.
Both arguments are bounded above, by (F5) and $d\sqrt R\le1$.
Expanding the exponential of the affine function costs another
$O(Rd^2)$. Multiplication by $v\in C^{1,1/2}$ proves (F7).

For clarity, differentiating the Poisson formula can be done on a
fixed smooth cutoff at $\zeta$ of radius $\delta$, equal to one up
to $\delta/2$, with derivatives of order $j$ bounded by $K_j\delta^{-j}$.
Split the source into the cutoff times $Y_{\rm lin}$, the cutoff times
the remainder, and the far part. On the first part transfer either one
or two angular derivatives onto the source. It is bounded after this
by $K\delta^{-j}$ and is supported in $d\le\delta$, giving
$K\delta^{1-j}$ after Poisson integration. For the far part integrate
$K d^{-1-j}$ outside $\delta/2$, giving $K(1+|\log\delta|)$ or
$K/\delta$. For the local remainder, differentiation at the fixed
point gives the integral of the kernel derivative times the remainder.
To justify it one can first restrict the area integral to $|z|<s<1$.
The omitted outer layer and its first two derivatives tend to zero
locally at the point, by transferring derivatives to the source near
$\zeta$ and using separation elsewhere. Here $F$ extends across an
open straight side by reflection and $U$ is smooth locally up to this
arc by the disk equation. No uniform size for this smooth neighborhood
is required. Formula (F7) now estimates the differentiated integral
absolutely. The angular integrals of $(1+\log(d/h))^2$ on circles of
radius $d\le1/4$ centered at $\zeta$, inside the disk, are bounded
independently of $d$. In polar angle $\beta$ measured from the inward
radius, $h/d=(2\cos\beta-d)/(1+|z|)$, and the two endpoint zeros
are simple with uniformly nonzero slope. For two derivatives the
integral is bounded by
$K\int_0^\delta(R+d^{-1/2})\,dd\le K\sqrt R$, and one derivative
costs at most $K(R\delta^2+\delta^{3/2})$. This proves (F6).

## 3. Both endpoints, variation and curvature

On an open complementary arc $(a_0,b_0)$ of length $\ell$ set
$D=H-CA^2$. By (F4)–(F6),
$$
       D''\le K_0-c_0 R,\qquad c_0>0 .                         \tag{F8}
$$
Indeed $|H''|\le K\sqrt R$ since $(1+\log(2+R))^2\le K\sqrt R$
for $R\ge1/2$, whereas $(A^2)''=2A^2(R+2(B')^2)\ge2m^2 R$.
Both endpoint limits of $D$ are nonnegative by §1. Thus
$$
 D_+(t):=D(t)+\tfrac12 K_0(t-a_0)(b_0-t)
$$
is nonnegative and concave here. Also $\int_{a_0}^{b_0}D/A\,dt=0$
by (E9), so $\int D_+\,dt\le K\ell^3$ by (F5). A nonnegative concave
function on an interval has integral at least half the length times
its supremum, by the two chords from a maximum point. Its variation
is at most twice its supremum. Hence
$$
                \sup |D|+\operatorname{Var}D\le K\ell^2 .        \tag{F9}
$$
Open-arc variation suffices here. The lengths in the two coordinates
are comparable by (F5). Since $B$ is convex and bounded on the arc,
$A^{-2}$ has uniformly bounded variation there, so (F9) gives (F1)
for the open segment.

We next show the endpoint limits of $D$ are exactly zero. The potential
$B$ has vanishing mean oscillation on shrinking intervals. Here is an
elementary proof. The kernel $-2\log|e^{it}-\xi|$ has uniformly bounded
mean oscillation on all short intervals. At distances up to twice the
interval length from its midpoint, subtract minus twice the logarithm
of that length and use the integrability of $|\log |s||$ after
rescaling. At larger distances use the derivative bound by a constant
times the reciprocal distance. Thus for any fixed small angular radius
$\epsilon$, the nearby part of the potential has mean oscillation at
most a constant times the mass within $\epsilon$ of the midpoint.
The distant part has oscillation $O(\ell/\epsilon)$ on an interval
of length $\ell<\epsilon/2$. The first bound tends uniformly to zero
as $\epsilon\downarrow0$ since $\nu$ is finite and has no atoms.
By (F5) this property passes to $A^2$ and hence to $D$ because $H$
is continuous.

At one endpoint of a fixed arc, approach from outside that arc.
No distinct complementary arc shares that endpoint, since it would
be an isolated point of the support of a nonatomic measure. All arcs
meeting a sufficiently short exterior interval therefore have arbitrarily
small length, as there are only finitely many above any fixed size.
On these arcs use (F9). On the support itself $D=0$ almost everywhere
by (E9), ignoring the countably many endpoints. The exterior one-sided
mean thus tends to zero. Vanishing mean oscillation forces the interior
one-sided mean to have the same limit. Since the interior endpoint limit
exists, it equals zero. The same argument works at both ends.

Extend $D$ by zero on $\operatorname{supp}\nu$. This gives a continuous
representative by (F9). In fact it is absolutely continuous. On each
open arc it is smooth with integrable derivative by the variation
bound, and extends continuously to the closed arc. Its extension by
zero elsewhere is in $W^{1,1}$. The series of these extensions
converges in $W^{1,1}$ by $\sum\ell^2<\infty$. By (F6) and
$A^2=(H-D)/C$ we obtain $A,B\in W^{1,1}$ on the circle.

Finally the radial imaginary part of $M$ in (F3) is the Poisson
extension of $-B'$, since $\partial_t\log|F'(se^{it})|
=-\operatorname{Im}M(se^{it})$ and the real logarithm is the Poisson
extension of $B$ by (F3). The real part of $M$ is positive with mean
one. Hence $M$ has bounded radial $L^1$ norms. Its analytic square
root exists because $\operatorname{Re}M>0$. This square root has
bounded radial $L^2$ norms and therefore strong $L^2$ radial convergence
by Parseval. Squaring gives strong $L^1$ radial convergence of $M$.
In particular $\nu$ is absolutely continuous. As $A$ is bounded
above and below this proves absolute continuity of the tangent angle
in physical arclength. Also $q=Q^*/A$ is continuous, and the zero
extension of $D$ proves the pointwise assertion on the whole curvature
support and completes (F1).

There is a further restriction on accumulation of straight segments.
At the midpoint $t_0$ of **each** complementary arc,
$$
                   R(t_0)\le K .                               \tag{F10}
$$
Indeed (F8) and the nonnegative endpoint values imply $R\le
(K_0+1)/c_0$ somewhere on the arc. Otherwise $D$ is strictly concave
and positive throughout, contradicting its weighted zero integral.
For every $\xi$ on the support, the distance to the midpoint is at
least $2\sin(\ell/4)\ge\ell/\pi$. The distance to any other point on
the arc is at most a constant times that to the midpoint. Applying
(F4) gives (F10). At any accumulation point $e^{it_*}$ of distinct
arcs Fatou's lemma then implies
$\int |e^{it_*}-\xi|^{-2}\,d\nu(\xi)<\infty$. In particular the
curvature mass in an angular interval of radius $h$ there is $o(h^2)$.
The same conclusion holds in arclength by (F5).

## 4. The angle inequality with a fifth-power error

Write $f+ig=e^{i\theta/2}q$ and let $U_0=f+g$, $V_0=f-g$.
Thus $J=U_0 V_0$. We first check that $V_0$ is bounded away from zero.
It is
$$
 (\cos(\theta/2)-\sin(\theta/2))\operatorname{Re}q
 -(\cos(\theta/2)+\sin(\theta/2))\operatorname{Im}q .
$$
The two flux components in (E6) have the required signs. Also
$\operatorname{Re}q\ge c q_\omega^{\rm real}$ for an absolute $c>0$,
where the latter is the inward flux for $-\Delta+\omega$ with the
same unit forcing. Indeed the Fresnel cosine integral
$\int_0^a t^{-1/2}\cos t\,dt$ is bounded below by a positive constant
times $\min(\sqrt a,1)$ from the proof of (E6). This follows on a
short initial interval by $\cos t\ge1/2$ and subsequently by the
positive lower bound at the first minimum and alternating intervals.
The corresponding integral with $e^{-t}$ in place of $\cos t$ is
bounded above by a constant times this minimum of $\sqrt a$ and one.
Use the same layer representation of $\sqrt t\,g_t$ as in (E6) and
rescale time. On the disk the real solution pulled back by $F$
solves $(-\Delta+\omega\rho)u_{\rm real}=\rho$. It dominates
$m^2(-\Delta+\omega M_0^2)^{-1}1$ with zero data by comparison.
The latter smooth radial function has strictly positive inward flux
by the Hopf lemma. The trace identity of §1 and (F5) give the desired
lower bound for $V_0$ since $\theta<\pi/2$.

Define $Z=A V_0$ and $\psi=1/V_0=A/Z$. On an open straight side
use $d/ds=A^{-1}d/dt$ to get
$$
 \frac{d^2\psi}{ds^2}
 =\frac1{A Z}\left(R-B'\frac{Z'}Z
                 +2\left(\frac{Z'}Z\right)^2-\frac{Z''}Z\right)
 \ge\frac1{A Z}\left(\frac34 R-\frac{Z''}Z\right)\ge-K_1 .      \tag{F11}
$$
The first inequality follows by completing the square and (F4).
For the second use $Z$ a real linear combination of the components
of $Q^*$, (F6) and the positive lower bounds. In particular the
reciprocal is convex wherever $R$ is sufficiently large. This is
a local assertion, with no assumption at the endpoints.

The continuous function $\psi+K_1(s-s_I)^2/2$ is convex on $I$,
where $s_I$ is its midpoint. Equations (E10) and (F1) now give
$$
              \int_I(J-C)\psi\,ds\ge -K_2 L_I^5 .              \tag{F12}
$$
An interval where $Z''\le 3RZ/4$ throughout has zero error in
this estimate. The same is true if the reciprocal is convex by any
other argument.

Use a bar for arclength averages on the entire boundary. Summing
(F12) and writing $U_0=C/V_0+(J-C)\psi$ gives
$$
 \begin{aligned}
 \operatorname{Re}(e^{i\theta}\bar q^{\,2})
 =\bar U_0\bar V_0
 &\ge C+
 \frac{C}{\bar V_0}\,\overline{\frac{(V_0-\bar V_0)^2}{V_0}}
 -\frac{K_2\bar V_0}{P}\sum_I L_I^5 . 
 \end{aligned} \tag{F13}
$$
Here $\bar q$ denotes the average, without complex conjugation.
Indeed $\bar V_0\overline{1/V_0}-1=
\overline{(V_0-\bar V_0)^2/V_0}/\bar V_0$.
As in (E11)–(E12), integrating the equation for $u$ identifies
$P^2\operatorname{Re}(e^{i\theta}\bar q^{\,2})$ with
$\pi^2\cos\theta(1-x_\Omega^2)$. This yields the first part of (F2).

For the second, parametrize the positively oriented boundary by
$\gamma(t)$ with speed $r$, $0\le t\le2\pi$, using complex Fourier
coefficients $c_j$. This parameter differs from the conformal angle.
Area and length give
$$
 \sum j|c_j|^2=1,\qquad \sum j^2|c_j|^2=r^2,\qquad
 \int_0^{2\pi}|\gamma'(t)-i c_1 e^{it}|^2dt\le4\pi(r^2-1),
$$
since $j^2\le2(j^2-j)$ for integers $j\ne1$. On a segment
$\gamma'$ is constant of modulus $r$ on an interval of length
$w=L_I/r\le\pi$, by the triangle inequality on the rest of the
closed curve. The least squared error of approximation by a complex
multiple of $e^{it}$ on that interval is
$$
 r^2 w\left(1-\left|\frac1w\int_0^w e^{it}\,dt\right|^2\right)
   \ge \frac{r^2 w^3}{3\pi^2}.
$$
Use $1-\cos(t-s)\ge2(t-s)^2/\pi^2$ in the double integral.
Consequently $\sum L_I^3\le12\pi^3 r(r^2-1)$ and
$\sum L_I^5\le(\sum L_I^3)^{5/3}$ as required.

## 5. Matching a free arc to a straight segment

There is a stronger conclusion where one end of a segment adjoins
an open arc on which $J=C$. In particular this applies when there
are no other segments on that side in a neighborhood. Let $x>0$
measure arclength from the endpoint on either side. Write $\Phi(x)$
for the nonnegative total turn up to distance $x$ on the free arc
and $J_{\rm flat}(x)$ for the value at distance $x$ on the segment.
For some $\gamma\ge0$ we have
$$
 \Phi(x)=\gamma\sqrt x+O(x^{1+\beta}),\qquad
 \frac{J_{\rm flat}(x)-C}{2C}=\gamma\sqrt x+O(x),
                       \qquad 0<\beta<1/2 .                    \tag{F14}
$$
If $\gamma=0$ the second error also improves to $O(x^{1+\beta})$.
Thus the average curvature on the shrinking free arc either diverges
as $\gamma/\sqrt x$ or tends to zero. In particular a circular arc
of positive curvature cannot meet a straight segment at a maximizer.

Choose the circle coordinate so the endpoint has $t=0$ and the flat
side has $t>0$, reflecting the section and parameter disk if necessary.
The analytic logarithm of $F'$ extends continuously to the circle.
Its real boundary part is $B$, now continuous, and its imaginary
part is the normal angle minus $t$ up to a constant, by the uniform
convergence of the normals in §1. Set
$$
 \mathcal L(w)=\log F'(e^{iw})-\log F'(1)+iw
$$
in a small upper half disk. Its imaginary part vanishes on the flat
side. Its real part on the free side equals $h(t)$, where we define
$h(t)=\frac12\log(H(t)/H(0))$ near zero on both sides. This is defined
because $H(0)=C A(0)^2>0$, and $h$ is $C^{0,\alpha}$ for any
$0<\alpha<1$ by (F6). Reflect $\mathcal L$ by conjugation across the
positive axis. Now $G(w)=\mathcal L(w^2)$ is analytic in a small
right half disk, continuous up to zero, with
$G(\bar w)=\overline{G(w)}$ and real boundary part $h(-y^2)$ at $iy$.

Let $g(y)$ be this real datum times a smooth even cutoff equal to one
near zero. The Cauchy integral
$$
         T(w)=\frac1\pi\int_{\mathbb R}\frac{g(y)}{w-iy}\,dy
$$
has real part the Poisson extension. A compactly supported
$C^{0,\alpha}$ datum gives a $C^{0,\alpha}$ extension of $T$ to the
closed half plane locally for $0<\alpha<1$. Indeed, in the derivative
integral subtract $g(\operatorname{Im}w)$ since the differentiated
kernel has zero integral. This bounds $|T'(w)|$ by a constant times
$(\operatorname{Re}w)^{\alpha-1}$. For two points a distance $d$ apart,
move both horizontally to the right by $d$, connect them and integrate
this bound on the three segments. The difference $G-T$ reflects across
the imaginary axis by its zero real boundary part. Its real-axis
symmetry makes the extension odd. In particular $G$ is locally
$C^{0,\alpha}$ up to zero. Composition with the square root shows
$\mathcal L\in C^{0,\beta}$ near zero on the closed upper half disk
for every $0<\beta<1/2$. Thus $Y=\rho v$ is locally $C^{0,\beta}$
in the corresponding disk coordinates. The local boundary Schauder
estimate for the Poisson equation with zero data gives $Q^*$ and $h$
of class $C^{1,\beta}$ there.

Repeat the Cauchy integral argument for $G(w)-h'(0)w^2$. Its real
boundary datum after cutoff is even, $O(|y|^{2+2\beta})$, with
derivative $O(|y|^{1+2\beta})$. For this datum
$$
                T(w)=c_1w+O(|w|^{2+2\beta})
$$
with $c_1$ real, uniformly up to the imaginary axis. Indeed pair $y$
and $-y$ to give the kernel $2w/(w^2+y^2)$ on the positive half line,
and subtract the linear term $2w/y^2$. For $y>2|w|$ the remainder
is bounded by $K |w|^3/y^4$, giving the asserted order as $2\beta<1$.
For $|y|\le2|w|$ the subtracted term has the same integrated bound.
In the original kernel on this symmetric interval subtract the datum
at $\operatorname{Im}w$ and use its derivative bound. The integral of
the kernel alone is uniformly bounded there since the projection
of $w$ is at least $|w|$ from both endpoints. This proves the expansion
also on the boundary by continuity. The remaining odd analytic part
contributes a real linear term and $O(|w|^3)$. Consequently
$$
          \mathcal L(w)=c_2\sqrt w+h'(0)w+O(|w|^{1+\beta})
$$
with $c_2$ real and the square root positive on the positive axis.

On the negative axis the imaginary part is nonpositive by monotonicity
of the normal angle, so $c_2\le0$. On the positive axis use
$\log(J/C)=2(h(t)-\operatorname{Re}\mathcal L(t))$.
On the negative side $x=A(0)|t|+O(t^2)$ because $B-B(0)=h(t)$.
On the positive side $x=A(0)t+O(t^{3/2})$ from the expansion.
This gives (F14) with $\gamma=-c_2/\sqrt{A(0)}$. If $c_2=0$
the logarithmic discrepancy on the positive side is $O(t^{1+\beta})$
directly.

**Excluding any analytic turning arc at such a junction.**
More generally, a free arc cannot approach this endpoint with a
nonzero finite-order Taylor term in its turn under the following
regularity assumption. Suppose for some integer $m\ge1$ and some
$d_0>0$ one has
$$
             \Phi(x)=d_0 x^m+o(x^m)
$$
and the signed normal angle in arclength across the junction is
$C^{m-1,\alpha}$ for some $0<\alpha<1$. This would hold, for example,
if the curved arc had a regular real analytic parametrization up to
and including its endpoint. We derive a contradiction.

First $\mathcal L$ is locally $C^{m-1,\beta}$ up to the diameter
for any fixed $0<\beta<\min(\alpha,1/2)$. Indeed its imaginary
boundary part is the angle change composed with arclength, whose
derivative in $t$ is $A$. Starting with $A$ continuous and bounded,
the composition is $C^{0,\beta}$. The Cauchy integral estimate above,
rotated for the imaginary datum and localized by a cutoff, gives
$\mathcal L\in C^{0,\beta}$. Now $A$ has that regularity too and
arclength is $C^{1,\beta}$. Iterate up to $m-1$. For a
$C^{j,\beta}$ datum the same Cauchy integral estimate applies to each
derivative through order $j$ by integration by parts. Local Schauder
estimates in $-\Delta U=\rho(1-i\omega U)$, iterated with
$\rho=|F'|^2\in C^{m-1,\beta}$, give $h\in C^{m,\beta}$.

Let $P_m$ be the degree $m$ Taylor polynomial of $h$ at zero.
Subtract $P_m(w^2)$ from $G(w)$. The real datum after cutoff is even
and $O(|y|^{2m+2\beta})$, with derivative
$O(|y|^{2m-1+2\beta})$. In the paired Cauchy kernel subtract
$$
            2\sum_{j=0}^{m-1}(-1)^j w^{2j+1}/y^{2j+2}.
$$
On $y>2|w|$ the remainder is bounded by
$K_m |w|^{2m+1}/y^{2m+2}$, so its integral against the datum is
$O(|w|^{2m+2\beta})$. On the remaining interval each subtracted term
has the same integrated bound, and the original Cauchy integral obeys
it by the derivative argument just given for $m=1$. Including the
odd analytic part and returning to the upper half disk gives
$$
 \mathcal L(w)=P_m(w)+\sum_{j=0}^{m-1} b_j w^{j+1/2}
               +O(|w|^{m+\beta}),\qquad b_j\in\mathbb R .
$$
On the negative axis the polynomial is real. The imaginary part
either has a nonzero leading term of order strictly less than $m$
or is $o(|t|^m)$. Both alternatives contradict the proposed turn
since $x\sim A(0)|t|$. In particular no maximizer with a nontrivial
straight side can have a boundary made of finitely many regular
real analytic arcs extending analytically to their respective
endpoints. Indeed after merging collinear sides, an adjacent curved
analytic arc has a first nonzero Taylor term of its turn and meets
the regularity assumption. The conclusion does not apply to an arc
analytic only away from the junction.

## 6. Uniformity and the unresolved alternative

On a compact positive frequency interval the disk response has a
positive minimum modulus. The diameter estimate and compactness of
§1 of the extremal-section appendix show that any sequence of
maximizers, translated to centroid zero, has a subsequence converging
to a maximizer at a limiting frequency. In particular inradii are
uniformly positive. The numbers $C,C^{-1}$, perimeters and inverses
of $\cos(\theta/2)-\sin(\theta/2)$ are bounded by the continuity
statements there and positivity of the real part of the response.

The normalization gives $a$ at least the inradius and at most one.
After extraction the normalized maps converge locally uniformly to
a conformal map onto the limiting section. For detail, compactness
of bounded holomorphic maps and the derivative lower bound at zero
give a nonconstant univalent limit with image in the limiting open
section. The centers stay a positive distance from the boundary by
the bound of the conformal radius by twice the wall distance.
The inverse maps therefore converge along a further subsequence on
compact subsets of the limiting section to a disk-valued map, using
the interior limiting center and the maximum principle. Passing to
the limit in the inverse identity gives surjectivity.
By (F3) the representing measures converge weakly to that of the
limit, from convergence of the analytic functions $M$ on compact
subsets. This limiting measure has no atoms by §1. Hence the
small-arc mass bound used for any fixed $p$ in §1 is uniform over
the family. Otherwise shrinking arcs with masses bounded below
would give an atom of a subsequential limit. This proves uniform
bounds in the disk estimates, in (F5), and then throughout the proof.

At a first contact, division by the disk identity in (E12) and use
of (E4) now give
$$
      \cos\theta_\Omega\ge r^2\cos\theta_B-K\sum_I L_I^5 .
$$
If (E11) fails, at least one straight side has a point with
$Z''>3RZ/4$, in particular a point with bounded $R$ by (F6).
Moreover the positive variance term in (F13) must be smaller than
the straight-side error. Neither condition is contradicted by
the estimates above. The argument does not exclude straight sides
or prove exact (E11) for a general maximizer.
