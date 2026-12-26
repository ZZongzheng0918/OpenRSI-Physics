# Necessary conditions at a first contact with the disk

Zongzheng Zhang, Tsinghua University  
A shape-optimization appendix for [Physics Commons PC-90962](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605)

Throughout, $\Omega$ is a bounded open convex set of area $\pi$, $B$ is the unit disk, $P$ is perimeter and $r=P/(2\pi)$. Write
$$
 (-\Delta+i\omega)u=1,\qquad u\in H^1_0(\Omega),\qquad
 Q_\Omega(\omega)=\int_\Omega u,\qquad
 \theta_\Omega=-\arg Q_\Omega(\omega).
$$
The weak equation uses the bilinear form
$a_\omega(v,w)=\int(\nabla v\cdot\nabla w+i\omega vw)$.
For positive $\omega$ set
$$
 x_\Omega=\frac{\omega |Q_\Omega|}{\pi},\qquad
 b_\Omega=\frac{d\log x_\Omega}{d\log\omega}.
$$
A first contact means the **smallest positive frequency** at which some nondisk is at least as good as the disk in modulus. Statements about this contact are conditional on such a frequency existing.

**Results.** For every fixed positive frequency a maximizer exists. Every maximizer has $C^1$ boundary. If a nondisk ever reaches the disk, a first contact is attained by a nondisk maximizer. At this contact, if the attaining nondisk has no straight boundary segment of positive length, then
$$
              \cos\theta_\Omega\ge r^2\cos\theta_B,\qquad
              \operatorname{Re} Q_\Omega\ge r^2\operatorname{Re}Q_B .
 \tag{E1}
$$
This includes smooth sections of strictly positive curvature. It also covers strictly convex sections whose curvature can vanish or be singular. For a straight boundary segment we prove the averaged and one-sided conditions (E9) and (E10) below. We give a sufficient criterion on those segments for (E1), but do not prove that criterion for every maximizer. Even in the strictly convex case (E1) is a necessary condition. It does not settle the global comparison.

## 1. Compactness and scaling

For any bounded domain let $\lambda$ denote a Dirichlet eigenvalue sampled with probabilities equal to the squared projections of 1 on an orthonormal eigenbasis divided by area. Then $Q_\Omega/|\Omega|=\mathbb E(\lambda+i\omega)^{-1}$. In particular $0<\theta_\Omega<\pi/2$ and $0<x_\Omega<1$ for area $\pi$ and positive frequency. Also $b_\Omega>0$. Indeed $x_\Omega^2$ is the expectation for two independent samples $\lambda,\eta$ of
$$
        \frac{t(t+\lambda\eta)}{(t+\lambda^2)(t+\eta^2)},
        \qquad t=\omega^2 .
$$
Its derivative has numerator
$(\lambda^2+\eta^2-\lambda\eta)t^2+2\lambda^2\eta^2t+\lambda^3\eta^3$
over the squared denominator. The differentiated expectations converge on compact positive frequency intervals, by uniform bounds there from the resolvent formula. For a dilation of factor $a$,
$$
 Q_{a\Omega}(\omega)=a^4 Q_\Omega(a^2\omega),\qquad
 \left.\frac{d}{da}|Q_{a\Omega}(\omega)|\right|_{a=1}
 =2(1+b_\Omega)|Q_\Omega|.
 \tag{E2}
$$

We record a continuity estimate also needed for shape derivatives. Write $T_D=Q_D(0)$ for torsional rigidity. For nested bounded Lipschitz domains $D_1\subset D_2$ in a fixed ball and bounded $\omega\ge0$,
$$
       |Q_{D_2}(\omega)-Q_{D_1}(\omega)|
                  \le C (T_{D_2}-T_{D_1}) .
 \tag{E3}
$$
Extend functions by zero to the larger domain. Put $u_i=u_{D_i}$ and $e=u_2-u_1$. Galerkin orthogonality and symmetry give
$Q_{D_2}-Q_{D_1}=a_\omega(e,e)$. Since
$\operatorname{Re}a_\omega(e,\bar e)=\|\nabla e\|_2^2$, boundedness and orthogonality give $\|\nabla e\|_2\le C\inf_{w\in H^1_0(D_1)}\|\nabla(u_2-w)\|_2$, using the Poincaré inequality on the fixed ball.

Let $G_i$ denote the inverse Dirichlet Laplacian on $D_i$, restricted and extended by zero as needed. Set $v=1-i\omega u_2$, so $u_2=G_2v$ and $|v|\le1$ by subharmonicity of $|v|^2$ with trace one, or the truncation test in §7 of the [main note](proof.md). The gradient projection onto the smaller space is $G_1v$. The squared best approximation error is
$$
 \int\bar v (G_2-G_1)v\le\int 1\,(G_2-G_1)1=T_{D_2}-T_{D_1}.
$$
Indeed $G_2-G_1$ preserves positivity by the maximum principle, so
$|(G_2-G_1)v|\le(G_2-G_1)|v|$ by testing real projections of $v$. This proves (E3).

On convex domains with a full-dimensional Hausdorff limit, (E3) and inclusion between dilates of the limit about an interior point imply continuity of $Q_\Omega$. Such inclusions follow by uniform convergence of support functions. Joint continuity in frequency and domain follows also from the spectral formula, since all eigenvalues are bounded below by those of a common containing ball in the sense $\lambda\ge\lambda_1(\text{ball})$. For the same reason the first frequency derivative is jointly continuous, by uniformly bounded second derivatives and difference quotients.

To see compactness for maximization, translate the centroid to zero. If the diameter is $L$, the section lies in a strip of width at most $2\pi/L$, by adding the areas of the two triangles with a common diameter as base and vertices at the extreme transverse positions. Thus $\lambda_1\ge L^2/4$ by the interval Poincaré inequality, and $|Q_\Omega|\le4\pi/L^2$. A maximizing sequence therefore has bounded diameter. Blaschke selection, area continuity for convex bodies and the preceding continuity argument give a maximizer.

Suppose a nondisk ever attains or exceeds the disk. A sequence of such sections with frequencies tending to the infimum again has bounded diameter. By [Theorem 1 of the main note](proof.md), their relative perimeter excesses are bounded away from zero **uniformly** in frequency. Perimeter continuity gives a nondisk limit. At zero frequency strict Saint-Venant excludes such a limit. Thus the first frequency $\omega_*>0$ is attained. Every section there has modulus at most the disk's by continuity from below. At any attaining nondisk we have
$$
                   x_\Omega=x_B,\qquad b_\Omega\ge b_B .
 \tag{E4}
$$
The second assertion follows from the left derivative of the log ratio at that fixed section. This first-contact argument uses the uniform near-disk theorem. The remaining statements for a maximizer at a fixed frequency require no such theorem.

## 2. Cutting a corner

If a boundary point has more than one supporting line, translate it to zero and enclose the section in its tangent sector of opening $\alpha<\pi$. Write polar angle $\vartheta$ from the bisector. Choose $1<\beta<\min(2,\pi/\alpha)$. Near the corner,
$$
       |u|\le C |x|^\beta,\qquad
       \int_{\Omega\cap B_\epsilon(0)}|\nabla u|^2
                      \le C\epsilon^{2\beta}.
 \tag{E5}
$$
In fact $-\Delta u=1-i\omega u$ has modulus at most one. In the truncated sector, $C|x|^\beta\cos(\beta\vartheta)-|x|^2/4$ is nonnegative and dominates both signs of the real and imaginary boundary data for large $C$. It has negative Laplacian one. The first bound follows by comparison. For the second, test the equation by $\chi^2\bar u$ with a cutoff equal to one up to radius $\epsilon$, zero beyond $2\epsilon$ and gradient bounded by $C/\epsilon$. The resulting bound is a constant times $\epsilon^{2\beta}+\epsilon^{2+\beta}$.

Cut off the tip by a line perpendicular to the bisector at distance $\epsilon$ from zero. The removed area $a_\epsilon$ is comparable to $\epsilon^2$. The containing sector gives the upper bound and a fixed interior triangle with one vertex at zero gives the lower bound. The cut lies within radius $C_\alpha\epsilon$. A cutoff of $u$ vanishing on a neighborhood of that cap is a competitor on the cut domain $D_\epsilon$ with squared gradient error $O(\epsilon^{2\beta})$ by (E5). The Galerkin argument in (E3) gives
$$
 |Q_\Omega-Q_{D_\epsilon}|=O(\epsilon^{2\beta})=o(a_\epsilon).
$$
Restoring the area by dilation of factor $(1-a_\epsilon/\pi)^{-1/2}$ increases the modulus by
$(1+b_\Omega)|Q_\Omega|a_\epsilon/\pi+o(a_\epsilon)$
by (E2) and joint continuity of the derivative. This contradicts maximality. Hence every boundary point has a unique supporting line. The normal is continuous by compactness and the closed graph of the normal relation. Local convex graph representations give $C^1$ regularity.

## 3. Boundary flux and its quadrant

For a $C^1$ convex section let $n$ be the outward unit normal, and put
$q=-\partial_n u$. This trace is well defined in $L^2(\partial\Omega)$. We recall why the needed $H^2$ estimate holds even without a bound on curvature. On a smooth convex domain with zero Dirichlet data the divergence theorem gives
$$
 \int (|\Delta w|^2-|D^2w|^2)
   =\int_{\partial\Omega} \kappa |\partial_n w|^2\,ds\ge0 .
$$
For real $w$ use the divergence of $\Delta w\nabla w-D^2w\,\nabla w$ and differentiate the zero data along the boundary. Then sum the two real components. Approximate the domain from outside by smooth convex sets, for instance by circular smoothing of the support function followed by adding a small constant. Extend the source by zero and use the smooth-domain estimate, first for smooth data and then by density. Uniform $H^1$ bounds after zero extension and the second derivative bound restricted to $\Omega$ give a weak limit supported in the closure, solving the Dirichlet problem by interior tests. This proves $H^2$ regularity and the bound for $L^2$ sources on $\Omega$.

In fact the flux satisfies
$$
                  \operatorname{Re} q\ge0,\qquad
                  -\operatorname{Im} q\ge0
             \quad\text{almost everywhere on }\partial\Omega .
 \tag{E6}
$$
Here is a proof using the survival function $U(t,x)=e^{-tL}1(x)$ of the Dirichlet Laplacian $L=-\Delta_D$. Put $g_t=-\partial_n U(t,\cdot)$. For $t>0$ the spectral formula gives continuity in $t$ in the graph norm of $L$, hence of $g_t$ in boundary $L^2$. Use a jointly measurable representative. At a fixed time the inward radial derivative along almost every ray from an interior point exists at the boundary and agrees with the gradient trace dotted with the ray direction. This follows by restricting the $H^2$ function near the boundary to radial intervals by Fubini, and the trace by one-dimensional approximation. In polar coordinates the boundary is a Lipschitz radial graph bounded away from zero. The gradient trace is normal by zero boundary data.

At a boundary point $p$, $p+R(\Omega-p)$ contains $\Omega$ for $R>1$. Comparing the heat equations on the two domains and using scaling gives
$$
 U(t_2,x)\le U(t_1,p+(x-p)/R),\qquad
 R=\sqrt{t_2/t_1},\qquad 0<t_1<t_2 .
$$
Take $x$ on the inward radial segment ending at $p$, divide by distance to $p$ and pass to the trace. The common positive cosine with the normal cancels. Comparison with the supporting half-plane, whose survival at normal distance $d$ is $\operatorname{erf}(d/(2\sqrt t))$, gives the upper bound in
$$
 0\le\sqrt{t_2}\,g_{t_2}(p)\le\sqrt{t_1}\,g_{t_1}(p)\le 1/\sqrt\pi .
$$
These inequalities hold for almost every $p$ for each pair of times. By Fubini, for almost every $p$ the function $\sqrt t\,g_t(p)$ agrees almost everywhere in $t$ with a nonincreasing function. For instance take Lebesgue points in $t$ and average the two-time inequality over disjoint time intervals tending to each pair of points.

Now $q=\int_0^\infty e^{-i\omega t}g_t\,dt$ in boundary $L^2$. For a lower cutoff $\epsilon>0$ this is the trace formula for $e^{-\epsilon(L+i\omega)}u$, which converges in the graph norm to $u$. The upper tail converges exponentially in that norm by the spectral gap, and near zero the bound above is integrable. The flux integral also converges absolutely for almost every boundary point.

Both integrals
$$
 \int_0^a t^{-1/2}\cos t\,dt,\qquad
 \int_0^a t^{-1/2}\sin t\,dt
$$
are positive for $a>0$. For the sine this follows by alternating half-periods with decreasing weight. For cosine, the first positive part is at least $(4/3)\sqrt{\pi/2}$ by the chord on $[0,\pi/2]$, while the first negative part has magnitude at most $2/\sqrt{\pi/2}$. The remaining half-periods alternate with decreasing magnitudes. Rescale to frequency $\omega$ and apply the layer representation of the nonnegative decreasing function $\sqrt t\,g_t(p)$ to the flux integral. This proves (E6).

## 4. First variations including straight segments

Fix a maximizing section at positive frequency. Put
$$
 J=\operatorname{Re}(e^{i\theta_\Omega}q^2),\qquad
 C=\frac{(1+b_\Omega)|Q_\Omega|}{\pi}>0 .
$$
For a smooth ambient deformation $x\mapsto x+tX(x)$, write $V=X\cdot n$ for its outward normal speed. The derivative of the modulus after area restoration is
$$
                  \int_{\partial\Omega}(J-C)V\,ds .
 \tag{E7}
$$
To verify the unnormalized derivative, pull the stationary functional
$2\int u-a_\omega(u,u)$ back to the fixed space. The pulled-back coefficients are differentiable in operator norm and the form remains coercive in real part on conjugate tests. The inverse and hence the stationary solution depend differentiably on $t$. The solution derivative drops out by stationarity. The derivative of $Q$ is
$$
 \int_\Omega\left[
 (2u-\nabla u\cdot\nabla u-i\omega u^2)\operatorname{div}X
       +2\nabla u\cdot (DX)\nabla u\right]
 =\int_{\partial\Omega}q^2V\,ds .
$$
Indeed the integrand is the divergence of
$(2u-\nabla u\cdot\nabla u-i\omega u^2)X+2(X\cdot\nabla u)\nabla u$.
The $H^2$ estimate justifies integration by parts, with products of first derivatives in $W^{1,1}$ and the corresponding products of boundary traces. Projecting on the phase of $Q$ and using (E2) for the area derivative $\int V\,ds$ gives (E7).

Here is a useful extension of (E7). Choose an interior origin and write the boundary as $R(e)e$ for a unit direction $e$. If a family of convex sections has radial displacement
$$
            R_t(e)-R(e)=t d(e)+o(t)\quad\text{uniformly},\qquad t\downarrow0 ,
$$
with continuous $d$, then (E7) applies with $V=d(e)e\cdot n$. For smooth $d$ the prescribed radial displacement is an ambient deformation using a cutoff away from the origin. For general $d$ bracket the new domain between two smooth *deformations* of the old one with radial velocities differing from $d$ by at most $3\epsilon$ and lying on either side with slack $\epsilon$. The approximating domains can be Lipschitz and need not be convex. The difference in $Q$ between either approximation and the actual domain is bounded by (E3) using the torsion difference of the two brackets. Divided by $t$, the latter is $O(\epsilon)+o(1)$ for fixed $\epsilon$, by the unnormalized derivative formula at zero frequency. Area has the same approximation property. Let $t$ tend to zero and then $\epsilon$ tend to zero. This proves the stated extension.

Let $h(\xi)=\max_{\overline\Omega}x\cdot\xi$ be the support function. For any continuous real $f$ on the unit circle use the convex sets cut out by
$$
                    x\cdot\xi\le h(\xi)+t f(\xi)\qquad(|\xi|=1)
$$
and take their interiors. Their radial functions are minima of $(h(\xi)+t f(\xi))/(e\cdot\xi)$ over $e\cdot\xi>0$. Minimizers have denominator uniformly bounded away from zero, since the section contains a fixed ball around the origin and stays bounded for small $t$. At $t=0$ the unique minimizer is the normal $n$ at $R(e)e$. By compactness the perturbed minimizers converge uniformly to this normal. Comparing the two minima using each other's minimizer gives
$$
             R_t(e)-R(e)=t\frac{f(n)}{e\cdot n}+o(t)
$$
uniformly. Maximality for both $f$ and $-f$ gives
$$
                \int_{\partial\Omega}(J-C)f(n)\,ds=0
                    \quad\text{for every continuous }f .
 \tag{E8}
$$

Thus the pushforward of $(J-C)\,ds$ under the normal map is zero. Each fiber is a single point or a closed straight segment. The nontrivial fibers form an at most countable family by disjointness of their relative interiors. Off these fibers the signed measure is zero, as one sees by testing compact subsets there whose normal images are compact with the same preimages. Consequently
$$
 \begin{aligned}
 J&=C\quad\text{almost everywhere off the straight segments},\\
 \int_I(J-C)\,ds&=0\quad\text{on every maximal straight segment }I .
 \end{aligned}
 \tag{E9}
$$

One also has
$$
        \int_I(J-C)\psi\,ds\ge0
       \quad\text{for every continuous convex function }\psi\text{ on }I.
 \tag{E10}
$$
Here convexity refers to the arclength variable. To prove this, take $p$ in the relative interior of $I$ and adjoin $p+t n(p)$ by convex hull. Its first normal speed is the piecewise linear tent on $I$ with value 1 at $p$ and 0 at both endpoints, extended by zero elsewhere.

For detail, denote this continuous tent by $\tau$. The new point at direction $e$ on the hull boundary can be written $(1-\lambda)y+\lambda(p+t n(p))$ with $y$ in the old closure. Projection onto the old normal at $x=R(e)e$ yields
$0\le (R_t-R)e\cdot n(x)\le\lambda t$.
Along any sequence of directions converging as $t\to0$, pass to limits of $y,\lambda$ and $x$. A positive limiting $\lambda$ forces $p$ to lie on the limiting support line and the limiting $x$ to be a convex combination with that weight on $p$ in $I$. This bounds the limiting weight by $\tau(x)$ at the limit point. Conversely, if the limit point is in the relative interior of $I$, the old points eventually lie on $I$ and the hull contains the triangle above $I$ of height $t\tau$. Its intersection with the radial ray has normal displacement at least $t\tau(x)-O(t^2)$, since the tangential shift is $O(t)$ and the tent is Lipschitz. At other limit points the zero lower bound suffices. This sequential argument proves the uniform expansion needed in (E7).

Maximality gives $\int_I(J-C)\tau\,ds\le0$. Letting the apex tend to either endpoint and using dominated convergence gives this inequality for the two affine endpoint weights. They sum to one and (E9) forces equality for each. Every convex polygonal function is an affine function minus a nonnegative linear combination of tents, by its slope jumps. Uniform approximation now proves (E10).

## 5. The angle obstruction and the remaining gap

Write $f+ig=e^{i\theta_\Omega/2}q$. By (E6), $f\ge0$ almost everywhere, and $J=f^2-g^2$. With no straight segments, (E9) yields $f=\sqrt{C+g^2}$ almost everywhere. Denote the arclength average by an overline on real functions. Jensen's inequality for $s\mapsto\sqrt{C+s^2}$ gives
$$
     \bar f^2-\bar g^2\ge C,\qquad
     \operatorname{Re}\left(e^{i\theta_\Omega}
              \left(\int_{\partial\Omega}q\,ds\right)^2\right)\ge P^2 C .
 \tag{E11}
$$
Integrating the equation gives $\int_{\partial\Omega}q\,ds=\pi-i\omega Q_\Omega$. The left side of (E11) is therefore $\pi^2\cos\theta_\Omega(1-x_\Omega^2)$. This proves
$$
       \cos\theta_\Omega(1-x_\Omega^2)
         \ge 4r^2\frac{|Q_\Omega|}{\pi}(1+b_\Omega).
 \tag{E12}
$$
For the disk, the flux is constant by rotational symmetry and the scaling derivative (E2) shows $J=C$ directly. Thus (E12) is an equality on the disk for every positive frequency. At first contact, division by this identity and (E4) give (E1).

For a maximizer with straight segments, the precise missing contribution can be bounded from one side. Pointwise,
$$
 f-\sqrt{C+g^2}=\frac{J-C}{f+\sqrt{C+g^2}} .
$$
The right side vanishes off the segments. On each segment its integral is nonnegative if the bounded reciprocal $\psi=(f+\sqrt{C+g^2})^{-1}$ agrees almost everywhere with a convex function there. Indeed a bounded convex function on the interior has a continuous extension by its one-sided limits, and (E10) applies. If this holds on every segment, then $\bar f\ge\overline{\sqrt{C+g^2}}$ and the same angle restriction follows. Conversely, a maximizer at first contact violating (E1) must have at least one straight segment where the integral of the right side is strictly negative and this convexity fails. No convexity of the reciprocal has been assumed in deriving (E8)–(E10).

In summary, a proof based on (E1) would still have to exclude the permitted angles for strictly convex competitors and address the straight-segment alternative. Exclusion of corners alone does not justify a pointwise optimality condition on a flat side.

## 6. Concave fluxes available on a flat side

For a maximal straight segment $I$ and any $a>0$ the cumulative heat flux
$$
                   H_a(p)=\int_0^a g_t(p)\,dt
$$
has a nonnegative concave representative on the relative interior of $I$. This holds on any $C^1$ convex section and does not require maximality.

Let $n$ be the common outward normal on $I$. For a Brownian motion $B_s$ with generator $\Delta$ starting at zero, fix a sample path on $[0,1]$ and $\epsilon>0$. Consider the set of pairs $(p,\lambda)$ with $p$ in the interior of the segment, $0<\lambda<\sqrt a$, and
$$
           p+\lambda(B_s-\epsilon n)\in\Omega
                    \quad\text{for all }0\le s\le1.
$$
This set is convex in the two scalar coordinates along the line and in scale, since each path constraint is affine before taking the preimage of $\Omega$. Its vertical sections are intervals. To see why their lengths are concave, first note that either all sections are empty or every interior $p$ has a nonempty section. Indeed, if some pair is admissible, take its convex combinations with $(p_0,0)$ for $p_0$ anywhere on the closed segment, keeping positive weight on the admissible pair. These combinations with positive scale again satisfy all strict domain constraints. The interval-length inequality now follows by taking convex combinations of two vertical sections.

Average the lengths over paths and multiply by $2/\epsilon$. Brownian scaling and the heat survival formula show that
$$
             \frac{2}{\epsilon}\int_0^{\sqrt a}
                     U(\lambda^2,p-\epsilon\lambda n)\,d\lambda
$$
is concave in $p$, with the heat solution set equal to zero outside the section. The supporting half-plane bounds $U$ here by $\operatorname{erf}(\epsilon/2)\le\epsilon/\sqrt\pi$. By the same trace argument as in §3, now on inward normal line segments, the expression tends to $H_a(p)$ for almost every $p$. The uniform bound and concavity give convergence along subsequences locally uniformly on the relative interior, so the limit has the claimed representative.

Likewise the flux $q_\sigma$ for the **real** equation $(-\Delta+\sigma)u_\sigma=1$ with $\sigma>0$ has a concave representative, by
$$
           q_\sigma(p)=\int_0^\infty \sigma e^{-\sigma a} H_a(p)\,da .
$$
The integral converges locally uniformly by $H_a\le 2\sqrt{a/\pi}$. The same concavity holds at $\sigma=0$ by taking the increasing limit of $H_a$ as $a\to\infty$. This limit is finite by the trace integral and is bounded by the inradius using the distance barrier $r_* d-d^2/2$ from §3 of [the conformal appendix](conformal.md), where $d$ is boundary distance and $r_*$ the inradius. Consequently, at a maximizing section (E10) gives
$$
 \int_I(J-C)H_a\,ds\le0,\qquad
 \int_I(J-C)q_\sigma\,ds\le0,\qquad
 \int_I\frac{J-C}{\epsilon+q_\sigma}\,ds\ge0
                  \quad(\sigma\ge0,\ \epsilon>0).
$$
The last inequality uses the convex decreasing reciprocal on positive arguments. Bounded concave representatives are extended by their one-sided limits at the segment endpoints. This provides real test functions for the segment conditions. The oscillatory kernel in (E6) has no such positive mixture representation in this argument, so these tests have not established the reciprocal condition of §5.
