# Second variations at straight sides and their junctions

Zongzheng Zhang, Tsinghua University  
Further research on [PC-90962](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605)

We use the [extremal-section appendix](extremal.md),
[straight-side estimates](flats.md) and [junction analysis](junction.md).
Throughout, fix a positive frequency $\omega$, put $\lambda=i\omega$
and let $\Omega$ be an area-$\pi$ convex maximizer of the modulus.
Write
$$
 \begin{gathered}
 (-\Delta+\lambda)u=1,\quad u|_{\partial\Omega}=0,\quad
 Q=\int_\Omega u,\quad \theta=-\arg Q,\\
 q=-\partial_n u,\quad J=\operatorname{Re}(e^{i\theta}q^2),\quad
 C=(1+b_\Omega)|Q|/\pi .
 \end{gathered}
$$
The outward normal is $n$. The turning support is the complement of
the open straight sides in the boundary. The previous results give
$u\in H^2\cap C^1(\overline\Omega)$, a $C^1$ boundary whose tangent
angle is absolutely continuous in arclength, $C>0$ and $J=C$ on the
turning support. On every maximal straight side the integral of
$J-C$ against any affine function of arclength is zero, and against
any convex function it is nonnegative, by (E9)–(E10).

We prove two results.

* **Localized stability.** Choose any point of the turning support as
  origin, and write the nearby boundary as $y=f(x)$, with $\Omega$
  above this graph, $f(0)=f'(0)=0$. Replace $f$ by $f+\phi$ on
  $[-\epsilon,\epsilon]$, leaving the boundary unchanged elsewhere,
  so the resulting section is convex. Let $\widehat\Omega_\phi$
  denote this section after restoring its area by dilation. Uniformly
  over all such nonzero replacements,
  $$
  \begin{aligned}
    |Q_{\widehat\Omega_\phi}|-|Q|
      &=-\int(J(x,f(x))-C)\phi(x)\,dx
        -C\,\mathcal E(\phi)+o(\mathcal E(\phi)),\\
    \mathcal E(\phi)
      &=\frac1{2\pi}\int_{\mathbb R}\int_{\mathbb R}
            \frac{(\phi(x)-\phi(y))^2}{(x-y)^2}\,dx\,dy ,
  \end{aligned}                                                   \tag{S1}
  $$
  as $\epsilon\downarrow0$, with $\phi$ extended by zero. The
  first term is nonpositive. In particular every sufficiently small
  localized replacement has a strict cost at least $C\mathcal E/2$.
  This holds even if it moves a junction, and even if other straight
  sides accumulate at the point. The proof uses only the listed
  first-order conditions and regularity, together with the conformal
  boundary parametrization from the straight-side note.
* **A global stability test.** Formula (S8) below gives a quadratic
  necessary condition for simultaneous displacements of the whole
  boundary. It applies to every real vector field in boundary $H^1$
  that is affine on each straight side and preserves area to first
  order. Convex admissibility is proved by approximation. The test
  includes mixed variations of the two ends of each straight side.

In particular the leading local second variation is consistent with
a square-root junction. These results do not exclude all such
junctions.

## 1. Boundary data and extensions for a small replacement

For a real function $\phi$ as above use the same symbol for its trace
on the graph, zero elsewhere. The Lipschitz constant of $\phi$ tends
uniformly to zero. Indeed the new convex graph has slopes between
the old slopes at $-2\epsilon$ and $2\epsilon$ on the modified
interval. The old slopes tend to zero. Set $E=\mathcal E(\phi)$.
Directly from the double integral, with $K$ independent of both
$\phi$ and small $\epsilon$,
$$
 \|\phi\|_2^2\le K\epsilon E,\qquad
 \|\phi\|_1\le K\epsilon\sqrt E,\qquad
 E\le K\epsilon^2\operatorname{Lip}(\phi)^2 .                    \tag{S2}
$$
For the first bound integrate the other variable over
$[2\epsilon,4\epsilon]$. For the last bound use the Lipschitz
estimate at distances below $\epsilon$ and the sup bound
$\epsilon\operatorname{Lip}(\phi)$ at larger distances.

The Dirichlet energy $E_\Omega$ of the real harmonic extension of
this trace to $\Omega$ satisfies $E_\Omega=(1+o(1))E$, uniformly.
In fact the circle parametrization $\gamma(t)=F(e^{it})$ of the
straight-side note is $C^1$ with nonzero speed by (F5) and the
boundary continuity of $\log F'$. By conformal invariance and the
circle Fourier series of the harmonic extension,
$$
 E_\Omega=\frac1{2\pi}\int_0^{2\pi}\int_0^{2\pi}
 \frac{(\phi(\gamma(t))-\phi(\gamma(v)))^2}
      {|e^{it}-e^{iv}|^2}\,dt\,dv .
$$
The constant follows by testing individual angular modes, using
$\int_0^{2\pi}|(1-e^{ijv})/(1-e^{iv})|^2\,dv=2\pi |j|$.
On a fixed short arc about the origin change to horizontal coordinates
$x,y$. The ratio of the new kernel to $(x-y)^{-2}$ tends uniformly
to one as the arc shrinks, by continuity and nonvanishing of the
horizontal derivative there. For each fixed arc and sufficiently
small $\epsilon$, the contributions with a variable outside it,
in either formula, are bounded by an arc-dependent constant times
$\|\phi\|_2^2$. First let $\epsilon$ shrink, then the fixed arc.

We also use a real Lipschitz extension $\Phi$ supported near the
origin with
$$
       \|\nabla\Phi\|_2^2\le K E,\qquad
       \|\nabla\Phi\|_\infty\le K\operatorname{Lip}(\phi),\qquad
       |\operatorname{supp}\Phi|\le K\epsilon^2 .                 \tag{S3}
$$
In the coordinates $(x,z)$ with $z=y-f(x)$ use
$$
       \Phi=\chi(z/\epsilon)\int \eta(b)\phi(x-zb)\,db .
$$
Here $\chi$ is smooth and compactly supported, equal to one near
zero, and $\eta$ is smooth and compactly supported with integral one.
This defines an extension on both sides of the graph. For small
$\epsilon$ it vanishes outside a box of size $K\epsilon$.
The Lipschitz bound uses (S2)'s sup estimate. For the energy bound,
before the cutoff take Fourier transforms in $x$. The two derivatives
produce $\xi\widehat\phi(\xi)$ times $i\widehat\eta(z\xi)$ and
$\widehat\eta'(z\xi)$ respectively. Integration in $z$ and Plancherel
bound the energy by a constant times
$\int|\xi|\,|\widehat\phi(\xi)|^2d\xi$, a constant multiple of $E$
by applying Plancherel to differences. The derivative of the cutoff
costs at most $K\epsilon^{-1}\|\phi\|_2^2$. The graph change of
coordinates has bounded distortion.

## 2. Exact energy identity for a vertical shear

All pairings below are bilinear. Put
$$
 a(v,w)=\int_\Omega(\nabla v\cdot\nabla w+\lambda v w).
$$
The map $T(x,y)=(x,y+\Phi(x,y))$ is bi-Lipschitz for small
$\epsilon$, preserves the vertical lines, and maps $\Omega$ to
the unnormalized replacement $\Omega_\phi$. Its Jacobian is
$j=1+\Phi_y$, and the pulled-back form $a_T$ has mass coefficient
$\lambda j$ and gradient matrix
$$
  j (DT)^{-1}(DT)^{-\mathsf T}
       =I+B_1+B_2,\qquad
  B_1=\begin{pmatrix}\Phi_y&-\Phi_x\\-\Phi_x&-\Phi_y\end{pmatrix},
  \qquad B_2=\frac{|\nabla\Phi|^2}{1+\Phi_y}\,e_y e_y^{\mathsf T}.
$$
Write $w=u_{\Omega_\phi}\circ T-u$. Then
$$
 a_T(w,v)=\int_\Omega\left(\Phi_y(1-\lambda u)v
                         -((B_1+B_2)\nabla u)\cdot\nabla v\right)
 \quad(v\in H^1_0(\Omega)).
$$
By coercivity on conjugate tests and (S3),
$\|w\|_{H^1}\le K\sqrt E$. Expanding $2\int jv-a_T(v,v)$ at
$v=u$ and using stationarity at $u+w$ gives exactly
$$
 Q_{\Omega_\phi}-Q=-\int q(x,f(x))^2\phi(x)\,dx
       -\int_\Omega\frac{|\nabla\Phi|^2}{1+\Phi_y}u_y^2
       +a_T(w,w).                                               \tag{S4}
$$
Indeed the part linear in $\Phi$ is the integral of
$(2u_xu_y,u_y^2-u_x^2+2u-\lambda u^2)\cdot\nabla\Phi$.
The vector field is divergence free and its boundary flux is
$n_yq^2$, with $n_y\,ds=-dx$ on the graph. This is the stress
identity used in the junction note. It is valid for a Lipschitz
test by $H^2$ regularity.

## 3. The local limit and its sign

Project $\Phi|_\Omega$ onto $H^1_0(\Omega)$ in the gradient pairing,
calling the result $p$. Thus $\Phi-p$ is the harmonic extension
from §1 and
$$
     \int_\Omega|\nabla p|^2=\int_\Omega|\nabla\Phi|^2-E_\Omega .
$$
One has $\|p\|_2=o(\sqrt E)$ uniformly. Indeed along any sequence
with shrinking supports the gradients of $\Phi/\sqrt E$ converge
weakly to zero in $L^2$, by (S3) and absolute continuity of the
integral of a fixed squared test function. Projection gives weak
convergence of $p/\sqrt E$ in $H^1_0$, so compactness gives strong
$L^2$ convergence.

Set $q_0=q(0,0)$. Since $\nabla u(0,0)=q_0 e_y$, the equation
after (S3) has leading forcing $q_0\int\nabla\Phi\cdot\nabla v$,
because $-B_1 e_y=\nabla\Phi$. The error is $o(\sqrt E)$ in the
dual of $H^1_0$. For the gradient terms use continuity of $\nabla u$,
(S3) and $\|B_2\|_2=o(\sqrt E)$. For the volume term use
$\|v\|_{L^2(\operatorname{supp}\Phi)}\le K\epsilon^{1/2}
\|v\|_{H^1}$ by the $L^4$ embedding. The mass term for $q_0 p$
is $o(\sqrt E)$ as just proved, and $a_T-a$ tends to zero in
operator norm. Coercivity gives
$$
                    \|w-q_0p\|_{H^1}=o(\sqrt E).
$$
In (S4) this yields
$$
 Q_{\Omega_\phi}-Q=-\int q^2\phi\,dx-q_0^2 E_\Omega+o(E).
$$
By (S2) the square of this change is $o(E)$, so taking the modulus
amounts to projection on $e^{i\theta}$ up to $o(E)$.

For the area correction write $I=\int\phi\,dx$. The new area is
$\pi-I$, and the dilating factor is $1+I/(2\pi)+O(I^2)$.
The derivative of the modulus under dilation of the old domain is
$2\pi C$ by (E2). That of the replacement differs by $O(\sqrt E)$.
In fact the derivative in frequency is $-i\int u^2$ by the weak
equation, and the change in this integral is $O(\sqrt E)$ by pullback,
the bound on $w$, and $\|j-1\|_2=O(\sqrt E)$. The second dilation
derivatives stay bounded by (E2)'s scaling formula, the spectral
representation in a fixed containing ball, and $|Q|>0$. Thus the
area correction is $C I+o(E)$ by (S2). Since
$\operatorname{Re}(e^{i\theta}q_0^2)=C$, this proves (S1).

On each original straight side meeting the modified arc, $\phi$ is
convex in the horizontal coordinate because the new graph is convex
and the old one affine there. It remains convex in arclength, including
the zero extension along the rest of that side. Indeed the perturbation
already vanishes near the ends of the fixed graph chart, and the
horizontal coordinate is affine on the entire side. The factor from
$dx$ to arclength is constant there. Hence (E10) gives
$\int (J-C)\phi\,dx\ge0$ on each such side. Elsewhere $J=C$.
This proves the strict cost asserted after (S1).

**Junction scale.** In the coordinates of (J1), let $x>0$ be the flat
side, $\alpha=2l+1/2$, with accumulated turn coefficient $\gamma>0$.
Use $\phi(x)=\epsilon^{1+\alpha}p(x/\epsilon)$ for a fixed real
Lipschitz function supported on $[-1,1]$, whenever the replacement
is feasible. Then
$$
 \frac{|Q_{\widehat\Omega_\phi}|-|Q|}{\epsilon^{2+2\alpha}}
  =-C\left(\mathcal E(p)+2\gamma\int_0^1 t^\alpha p(t)\,dt\right)+o(1).
                                                                  \tag{S5}
$$
This uses scale invariance of the double integral in (S1) under
rescaling its argument. On the flat half $p$ is convex and zero
beyond one, so it is nonnegative there. In particular for a square-root
junction the deficit has order $\epsilon^3$ with strictly positive
leading coefficient for every nonzero feasible profile.

For instance one can cut by the chord joining
$(-\epsilon,f(-\epsilon))$ to $(\epsilon,0)$. This replaces the
old convex graph by its maximum with the affine chord line, so it
is always feasible and changes the junction. In horizontal
coordinates $f'(-x)=-\gamma x^\alpha+o(x^\alpha)$ by (J1) and
the equivalence of small horizontal and arclength distances.
The rescaled replacement therefore converges in Lipschitz norm to
$$
 p(t)=\frac{\gamma}{1+\alpha}
       \left(\frac{1-t}{2}-(-t)_+^{1+\alpha}\right)
       \quad(-1\le t\le1)
$$
extended by zero. Formula (S5) holds with this limit, by (S2).
For $\alpha=1/2$ the integral contribution inside its parentheses
is $8\gamma^2/45$, in addition to the positive energy.

## 4. A global quadratic form

For trace data $g$ let $H_\lambda g$ solve
$(-\Delta+\lambda)H_\lambda g=0$ with trace $g$. Use the symmetric
bilinear Dirichlet-to-Neumann form
$$
              \mathcal D(g,h)=a(H_\lambda g,H_\lambda h).
$$
It is continuous on $H^{1/2}(\partial\Omega)$ by a bounded trace
extension and coercivity on zero-trace tests. Let $g_i$ denote the
trace of $\partial_i u$ for $i=1,2$. Thus $g_i=-q n_i$ and
$H_\lambda g_i=\partial_i u$. For a real boundary vector field $X$
write $g_X=\sum X_i g_i$. Put
$$
 \begin{aligned}
     m(X)&=\int_{\partial\Omega} X\cdot n\,ds,\\
     B(X)&=\int_{\partial\Omega} q^2 X\cdot n\,ds,\\
     T(X)&=\mathcal D(g_X,g_X)
                      -\sum_{i=1}^2\mathcal D(g_i,X_i g_X).
 \end{aligned}                                                  \tag{S6}
$$
For the moment take a Lipschitz extension to the plane with compact
support. Move every point by the linear path $p\mapsto p+tX(p)$.
On the boundary use counterclockwise arclength and write $X'=dX/ds$.
The expansion before normalizing area is
$$
 Q_t=Q+t B(X)+t^2\left[-T(X)
      +\tfrac12\int_{\partial\Omega}q^2\det(X,X')\,ds\right]+o(t^2).
                                                                  \tag{S7}
$$
This formula avoids differentiating the normal or the boundary flux
twice at a junction.

Here are details of the calculation. Set $M=DX$, $d=\operatorname{tr}M$,
$e=\det M$, and use the convention $M_{ij}=\partial_j X_i$. The
Jacobian is $1+td+t^2e$. The pulled-back gradient matrix has coefficients
of degree one and two
$$
             dI-M-M^{\mathsf T},\qquad MM^{\mathsf T}-eI .
$$
This follows from $M^2-dM+eI=0$ in dimension two. All expansions
are in bounded coefficients for fixed $X$ and small $t$.
The pulled-back solution depends differentiably on $t$ in $H^1_0$
by bounded inversion. Its derivative at zero is
$$
                  w_1=X\cdot\nabla u-H_\lambda g_X .
$$
Indeed the difference $w_1-X\cdot\nabla u$ solves the homogeneous
equation by differentiating on compact interior sets in physical
coordinates. To see this in distributions, change variables in the
integral against a compactly supported smooth test. Differentiating
the test and Jacobian gives
$\int u\,\operatorname{div}(\varphi X)=-\int\varphi X\cdot\nabla u$.
The trace is $-g_X$ by $u\in H^2$.

The same stationary expansion as in (S4) gives the first derivative
$B(X)$ by (E7)'s unnormalized formula, and the second coefficient
$$
 a(w_1,w_1)-\int_\Omega (M^{\mathsf T}\nabla u)\cdot
               (M^{\mathsf T}\nabla u)+\int_\Omega e\,K ,
 \qquad K=\nabla u\cdot\nabla u+2u-\lambda u^2 .
$$
Write $p=X\cdot\nabla u$. Then
$a(w_1,w_1)=a(p,p)-\mathcal D(g_X,g_X)$ by orthogonality.
Expanding the products in
$a(p,p)-\sum_i a(\partial_i u,X_i p)$ and subtracting the preceding
squared gradient term leaves precisely
$$
 \int_\Omega (u_y\nabla u_x-u_x\nabla u_y)
             \cdot (X_1\nabla X_2-X_2\nabla X_1).
$$
The first vector is $(-K_y,K_x)/2$ by the equation for $u$.
Integration by parts gives
$\tfrac12\int_{\partial\Omega} K\det(X,X')\,ds-\int_\Omega K e$.
Here $K=q^2$ on the boundary. Also
$a(\partial_i u,X_i p)=\mathcal D(g_i,X_i g_X)$ by the homogeneous
equation for $\partial_i u$. This proves (S7).
The integrations by parts are valid for smooth $X$ by $K\in H^1$.
For Lipschitz $X$ mollify its ambient extension. The maps converge
uniformly and in interior $W^{1,p}$ for finite $p$ on $\Omega$,
with uniformly bounded first derivatives. In the boundary term,
the tangential derivatives converge weakly star in $L^\infty$ by
uniform convergence and the uniform Lipschitz bound. Thus the
identity passes to the limit.

Let $\mathcal X$ consist of the periodic $H^1$ real vector fields
on the boundary which are affine in arclength on every straight
side. For every $X\in\mathcal X$ with $m(X)=0$ we claim
$$
        2\operatorname{Re}\big(e^{i\theta}T(X)\big)
         \ \ge\ \frac{\big(\operatorname{Im}(e^{i\theta}B(X))\big)^2}
                         {|Q|}.                               \tag{S8}
$$
In particular the real quadratic form given by subtracting the
right side from the left has negative index at most one on
$\mathcal X$. Translations and infinitesimal rotations lie in the
nullspace of its restriction to $m=0$.

First suppose the path used in (S7) is convex for both signs of
small $t$. Its area is exactly
$\pi+t m(X)+\tfrac12 t^2\int\det(X,X')\,ds$ by the boundary area
formula. With $m(X)=0$, dilation to restore area therefore adds
$-C\int\det(X,X')\,ds/2$ to the second coefficient of the modulus.
The linear modulus term vanishes since $\operatorname{Re}
(e^{i\theta}B(X))=C m(X)$ by the affine moments on each straight
side. Similarly the second boundary term after projection and area
normalization vanishes. In fact $\det(X,X')$ is constant on each
side and $J=C$ off the sides. The second coefficient of the modulus
after normalization is now
$$
     -\operatorname{Re}(e^{i\theta}T(X))
       +\frac{(\operatorname{Im}(e^{i\theta}B(X)))^2}{2|Q|}.
$$
It must be nonpositive. Translations preserve the domain up to
translation, and the linear path of an infinitesimal rotation about
zero is a rotation followed by dilation. Thus they give equality.
For a positive semidefinite form any vector of zero quadratic value
is in the nullspace by polarization.

## 5. Feasibility by approximation

We show that the preceding two-sided tests are dense in the indicated
space, including at sections with infinitely many straight sides.
Parametrize the boundary counterclockwise at unit speed by $\Gamma$,
and let $\kappa\ge0$ be the integrable derivative of its tangent angle,
given by the straight-side theorem. Then
$\det(\Gamma',\Gamma'')=\kappa$ almost everywhere.
First consider a $C^1$ field with absolutely continuous first
derivative such that
$$
                         |X''|\le K_X\kappa
                       \quad\text{almost everywhere}.
$$
The velocity of $\Gamma+tX$ stays nonzero for both signs of small
$t$. Its determinant with its derivative is at least
$\kappa[1-|t|(\|X'\|_\infty+K_X)-t^2K_X\|X'\|_\infty]$.
Thus its tangent angle is nondecreasing, with total increment
$2\pi$ by continuity of the turning number. The boundary field
is Lipschitz in Euclidean distance by the regular $C^1$ charts
and compactness. Extend componentwise to a compactly supported
Lipschitz field on the plane, so the perturbed curve is simple
for small $t$. The monotone angle implies convexity. For example
the signed distance along the curve to any fixed tangent line,
starting at its tangency point, increases and then decreases back
to zero by the sign of the sine of the angle change. This proves
the needed two-sided feasibility.

For general $X\in\mathcal X$, $X'$ as an $L^2(ds)$ function is
a function of the normal, up to null sets. Indeed each nontrivial
fiber of the normal map is a straight side, on which $X'$ is
constant almost everywhere. On the remaining fibers the inverse is
measurable, as also follows by taking the generalized inverse of
the continuous nondecreasing tangent angle on a cut circle.
Approximate this function in $L^2$ of the pushforward of $ds$ by
smooth functions of the unit normal, using density of continuous
functions for finite Borel measures and uniform approximation.
Subtract the arclength mean of each approximation and integrate
in arclength, fixing the same initial value as $X$. This gives
periodic $C^1$ fields converging in $H^1$, whose second derivatives
are bounded by a constant for each field times $\kappa$, by the
chain rule. If $m(X)=0$, subtract the multiple of $\Gamma$ needed
to set each approximant's $m$ to zero, using $m(\Gamma)=2\pi$.
This correction tends to zero in $H^1$ and preserves the bound
on the second derivative.

Lastly, (S6) is continuous in this approximation. The traces $g_i$
are in $H^{1/2}\cap L^\infty$. Products of two functions in this
space belong to the same space with a continuous product estimate
from the difference quotient norm, and $H^1$ convergence on the
boundary gives uniform as well as $H^{1/2}$ convergence. Thus all
the pairings converge, proving (S8).

In the special case $X=e\varphi$ for a fixed vector $e$, let $g$
denote the trace of $\partial_e u$. The left side of (S8) is
$$
 2\operatorname{Re}\left(e^{i\theta}
       \{\mathcal D(g\varphi,g\varphi)-\mathcal D(g,g\varphi^2)\}\right).
$$
This supplies a scalar test even when the endpoints of a straight
side have different displacements. Neither it nor (S8) is asserted
for arbitrary nonaffine data on a straight side. The local calculation
shows why a sign contradiction from a shrinking replacement alone
does not rule out (J1). A general global exclusion remains open.

## 6. A test using only the normal speed

Write $R$ for positive rotation by $\pi/2$ and $\tau=\Gamma'=Rn$.
Set $v=X\cdot n$, $b=X\cdot\tau$. Then (S8) is the following
inequality for the real quadratic form $\mathscr J$,
$$
 \begin{aligned}
  \mathscr J(v)
  :={}&2\operatorname{Re}\big(e^{i\theta}\mathcal D(qv,qv)\big)
      +2\int_{\partial\Omega}
          (C\kappa-\operatorname{Re}(e^{i\theta}q)) v^2\,ds\\
      &-\frac{(\operatorname{Im}(e^{i\theta}
                 \int_{\partial\Omega}q^2v\,ds))^2}{|Q|}
      \ \ge\ 0 .
 \end{aligned}                                            \tag{S9}
$$
Besides the normal components of the vector tests above, this holds for
**every real $v\in H^1(\partial\Omega)$, affine on each straight side,
with $\int v\,ds=0$**. At a square-root junction, simply choosing
$X=vn$ need not give an $H^1$ vector field. We justify the enlargement
below.

First, the straight-side note gives $A=|F'|\in W^{1,1}$ on the
circle, $Q^*=A q\in W^{1,p}$ in circle coordinates for finite $p>1$,
and $\operatorname{Re} q$ bounded below by a positive constant
as shown in the proof of (F11). Thus $q$ is absolutely continuous
in arclength. Since $|q|=(|g_1|^2+|g_2|^2)^{1/2}$ belongs to
$H^{1/2}$, so does $A=|Q^*|/|q|$ in circle coordinates. In fact
the angular and arclength parameters are bi-Lipschitz and we may
use the difference quotient norm, including for the reciprocal of
a function bounded away from zero. Hence $q=Q^*/A$ and
$n_i=-g_i/q$ belong to $H^{1/2}$ as well.

For the two components of $\nabla u$ the weak normal derivative is
$$
    \partial_n \nabla u=(\Delta u)n+R\,\partial_s(\nabla u)
              =(\kappa q-1)n-q'\tau .                          \tag{S10}
$$
For the first equality one can take the normal trace of
$D^2u-(\Delta u)I=R(D^2u)R$. The divergence of each row is zero.
Pairing with a smooth boundary test gives $R$ times the tangential
derivative of the gradient trace by integration by parts. This identity
also follows by approximating the components of $\nabla u$ in $H^1$
and applying Stokes' formula to each rotated gradient. Here
$\Delta u=\lambda u-1$ has boundary value $-1$ and $\partial_s n
=\kappa\tau$. All components of the last expression are integrable.
The trace pairing with continuous $H^{1/2}$ data agrees with their
integral against this density, by periodic smoothing in arclength,
converging uniformly and in $H^{1/2}$.

Since $g_X=-qv$, the second term subtracted in $T(X)$, projected
by the phase of $Q$, is therefore
$$
       \int_{\partial\Omega}
       \left((\operatorname{Re}(e^{i\theta}q)-\kappa J)v^2
                    +\tfrac12 J' b v\right)\,ds .
$$
Here $\kappa J=C\kappa$ almost everywhere. The last integral involving
$J'$ vanishes. Indeed $J'=0$ almost everywhere on the level set
$J=C$ by absolute continuity. On each straight side integrate by
parts with $J-C$, which vanishes at both ends. The derivative
$(bv)'$ is affine, so the integral is zero by the two moment
conditions. This proves (S9) on the normal components in (S8).

To obtain all the stated scalar tests approximate the normal by
periodic unit normals $n_j$ constructed by replacing $\kappa$ in its
angle integral by
$$
       \kappa_j=\frac{2\pi\min(\kappa,j)}
                         {\int_{\partial\Omega}\min(\kappa,j)\,ds} .
$$
Use the same initial normal. For large $j$ these densities are at
most $2\kappa$, converge in $L^1$ and vanish on every straight side.
Thus $n_j$ are Lipschitz and converge uniformly to $n$. They also
converge in $H^{1/2}$. On any sufficiently short subarc the total
turn is at most $\pi$ by absolute continuity, so the difference of
the two endpoint values of $n_j$ is bounded by a constant times the
difference of the values of $n$. Use dominated convergence in the
difference quotient norm, with uniform boundedness on separated
pairs. Now $X_j=v n_j$ belongs to $\mathcal X$, since $n_j$ is
constant on each straight side. The area correction by a multiple
of $\Gamma$ as in §5 tends to zero. The corrected normal components
converge to $v$ uniformly and in $H^{1/2}$. This suffices in (S9)
since $\kappa$ is integrable.

## 7. Which modes can have zero second variation?

There is a coercive estimate up to an $L^2$ error for (S9), despite
the possibility of $J$ becoming negative in the interior of a straight
side. In the circle parameter write
$$
                  V(t)=v(F(e^{it}))/A(t),\qquad
          [V]_{1/2}^2=\frac1{2\pi}\iint
            \frac{(V(t)-V(s))^2}{|e^{it}-e^{is}|^2}\,dt\,ds .
$$
For constants $c_0>0$ and $K<\infty$ depending on the section and
frequency, one has
$$
     \mathscr J(v)\ge c_0[V]_{1/2}^2-K\|V\|_{L^2(dt)}^2
                          +2C\int_{\partial\Omega}\kappa v^2\,ds .
                                                                  \tag{S11}
$$
This holds for the sum of the two classes of tests in §6 and does
not require a zero mean for the estimate itself.

To verify this, first replacing $\mathcal D$ by the Laplace form
$\mathcal D_0$ costs at most $K\|V\|_2^2$. Indeed
$$
    \mathcal D(g,g)-\mathcal D_0(g,g)=
                 \lambda\int_\Omega H_\lambda g\,H_0 g .
$$
The $L^2$ norm of $H_0 g$ is bounded by a constant times the boundary
$L^2$ norm by conformal transfer, (F5) and circle Poisson contraction.
The same bound for $H_\lambda g$ follows by subtracting the harmonic
extension and applying the zero-trace resolvent. Use $g=qv$.
The terms in (S9) with no derivatives other than $\kappa$ are also
bounded in absolute value by $K\|V\|_2^2$.

In the conformal double integral for $\mathcal D_0(qv,qv)$ use
the bilinear square and write the difference as
$$
 Q^*(t)(V(t)-V(s))+V(s)(Q^*(t)-Q^*(s)).
$$
The squared absolute integral of the second expression against the
kernel is bounded by $K\|V\|_2^2$ since $Q^*$ is Hölder of some
exponent greater than $1/2$ by (F6). The mixed term is bounded by
an arbitrarily small multiple of $[V]_{1/2}^2$ plus a constant times
$\|V\|_2^2$. The projected square of the first expression has weight
$A(t)^2 J(t)$ multiplying the real squared difference. This is at
least $m^2 C/2$ outside the compact set $J\le C/2$, with $m>0$
from (F5). That set lies inside the open straight sides, hence can
be covered by finitely many of them, with each covered portion
separated from the respective endpoints. For $t$ in such a portion
and $s$ outside its side, the kernel is bounded. When $s$ is in
the same side, $V$ there is in the two-dimensional space of affine
functions of physical arclength divided by $A(t)$. This space is
contained in the interval $H^{1/2}$ by §6. Its difference quotient
seminorm is bounded by a constant times its $L^2$ norm by finite
dimensionality. Thus the entire loss on the compact set is at most
$K\|V\|_2^2$, proving (S11).

In particular, if the Fourier coefficients of $V$ through some
sufficiently large absolute index vanish, then $\mathscr J(v)>0$
for nonzero $v$ in these spaces, by the Fourier formula of §1.
The zero-mean nullspace therefore has finite dimension. For a
nondisk maximizer it must contain at least three independent scalar
functions, the two components of $n$ and $(R\Gamma)\cdot n$. Indeed
a nonzero constant vector cannot be tangent to the entire boundary.
A linear dependence involving the last function would make the
infinitesimal rotation about some center tangent everywhere, which
forces the distance to that center to be constant by differentiation.
The three functions are genuine null directions by §4 and the
positive semidefinite inequality on the combined zero-mean space,
obtained by adding the approximations from §6 to the original vector
tests. This supplies a global spectral restriction. The constants
in (S11) have not been shown to exclude that third direction.

There is an exact low-frequency restriction on that third null
direction. Choose the normalized map with $F''(0)=0$, as in the
straight-side note, and take the rotation about $F(0)$. Identifying
planar vectors with complex numbers and using
$n=\zeta F'(\zeta)/|F'(\zeta)|$ for $|\zeta|=1$, its conformal speed
is
$$
         V_{\rm rot}(\zeta)=
         \operatorname{Re}\frac{i(F(\zeta)-F(0))}{\zeta F'(\zeta)} .
                                                                 \tag{S12}
$$
The holomorphic quotient inside the real part equals $i+O(\zeta^2)$
near zero and is continuous on the closed disk. In particular
$V_{\rm rot}$ has **no Fourier terms of indices $0,1,-1$**. More
generally, if the first nonlinear term in $F$ is $a_{m+1}\zeta^{m+1}$
with $m\ge2$, the quotient starts with
$i-i m(a_{m+1}/F'(0))\zeta^m$. The lowest nonzero absolute index
of $V_{\rm rot}$ is exactly $m$. Consequently every nondisk
maximizer must satisfy $c_0 m\le K$ for the constants in (S11),
by $[V_{\rm rot}]_{1/2}^2\ge m\|V_{\rm rot}\|_2^2$.
In particular a proof of strict positivity of (S9) on all nonzero
admissible speeds with the three stated Fourier terms absent would
suffice to rule out that maximizer, even with square-root junctions.
