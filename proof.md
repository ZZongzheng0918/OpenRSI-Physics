# Computing the cut time for the plate-ball system

Proposed full solution for [Physics Commons PC-90033](https://github.com/OpenRSI-Foundation/physics-commons/issues/691). The result is a proved computation rule. [Solver and certificate details](solver-notes.md) give the normalized implementation and additional analytical tests.

## Result and input convention

With the exact dynamics and the world-to-body convention of the question, write $C$ for the cut time. Then
$$
C=+\infty \quad\Longleftrightarrow\quad c_0=0\quad\text{and}\quad r\sin\theta_0=0.
$$
For every other input the rule below computes rational numbers $l,h$ with
$$
0\le l\le C<h,\qquad h-l<2^{-n}
$$
for any requested integer $n\ge0$. It only needs approximations of the four parameters with certified errors on this finite branch. There is no need to decide equality of two competing travel times or to detect the first singularity exactly.

The displayed equilibrium condition is an exact test. One may use a symbolic test or a promise of which branch applies. For rational $r,\theta_0,c_0$ it is elementary, as a rational angle in radians has zero sine only at zero. On general real inputs the two searches use certified approximations to the input reals on the finite branch. Section 8 proves that a single algorithm supplied only approximation oracles, without a branch promise, cannot in general compute even the compactified cut time continuously at all inputs.

In the notation of the question, a path has $\dot p=v,\ \dot R=R\widehat{Av}$ and starts at $(0,I)$. The candidate has $v=(\cos(\theta+\alpha),\sin(\theta+\alpha))$ with $\ddot\theta=-r\sin\theta$, $\theta(0)=\theta_0$, $\dot\theta(0)=c_0$, $r\ge0$. Competitors need only be measurable with speed at most one. In particular they need not have this prescribed curvature, or any symmetry.

The rule is exhaustive and may be very expensive. It does not assume a conjecture identifying cut points with any list of symmetry-generated Maxwell points.

## 1. Fixed-time energy and regular endpoints

Write $A u=(u_2,-u_1,0)$, $\widehat w x=w\times x$, and use the group law $(p,R)(q,S)=(p+q,RS)$. On $[0,T]$ allow arbitrary $L^2$ controls and put
$$
F_T(u)=(p(T),R(T)),\qquad E_T(u)=\tfrac12\int_0^T |u|^2 .
$$
A strictly faster admissible path exists exactly when one can hit the same endpoint with $E_T<T/2$. Indeed a faster path may be padded by a pause. Conversely Cauchy-Schwarz bounds the length by $\sqrt{2TE_T}$ and reparametrization by length enforces the speed bound. An energy minimizer exists for each reachable target. A bounded minimizing sequence has a weakly convergent subsequence in $L^2$, and its state curves have a common square-root modulus of continuity. Passing to a uniformly convergent state subsequence, the integral equation passes to the limit by weak convergence of controls and uniform convergence of the matrix factors. Energy is weakly lower semicontinuous.

Identify an orientation differential by $\delta R(T)R(T)^T=\widehat{\delta\omega}$. The endpoint differential in these coordinates is
$$
D_T(u)w=\int_0^T (w(t),R(t)Aw(t))\,dt. \tag{1}
$$
This follows by differentiating the equation for the relative rotation $Y=R_{u+w}R_u^T$, namely $Y'=Y\widehat{R_uAw}$, $Y(0)=I$. The iterated integral series is dominated at order $m$ by $\|w\|_1^m/m!$, giving the required smooth dependence on $L^2$ controls.

Define the straight-rolling set
$$
\mathcal S=\{(p,\exp(\widehat{Ap})):p\in\mathbb R^2\}.
$$
If (1) is not onto, some nonzero $(a,b)$ satisfies $a+A^TR(t)^Tb=0$ throughout the interval. Necessarily $b\ne0$. The horizontal projection of $R^Tb$ is constant. Its norm is constant as well, so continuity fixes its third component, even if that component vanishes. Thus $R^Tb=b$ and $Au(t)\times b=0$ almost everywhere. The generators commute and the endpoint belongs to $\mathcal S$. The controls are all collinear, or zero. This proves both that **every** control hitting a target outside $\mathcal S$ is regular and that every noncollinear arc, on any time interval, is regular. We have used only one direction of the implication for endpoints in $\mathcal S$.

A regular energy minimizer has a multiplier $\lambda=(a,b)\in\mathbb R^5$ giving
$$
u=a+A^TR^Tb,\qquad R'=R\widehat{Au},\qquad p'=u . \tag{2}
$$
For instance, take five control variations on which the endpoint differential is invertible and use the implicit function theorem to correct any kernel variation. First variation then annihilates the kernel, hence has the indicated form. Write $\mathrm{Exp}_T(\lambda)$ for the endpoint from (2) starting at $(0,I)$. The ODE has global solutions as $R$ stays orthogonal. With $m=R^Tb$, $m'=m\times Au$ gives $u'=m_3(-u_2,u_1)$, so the speed is the constant $\sigma=|a+A^Tb|$.

For the given candidate take
$$
a=r(\cos\alpha,\sin\alpha),\qquad
b=A(v(0)-a)+c_0 e_3,\qquad \lambda_0=(a,b).
$$
Indeed the heading $\phi$ of a unit-speed solution satisfies $\phi'=m_3$ and $\phi''=a_2u_1-a_1u_2=-r\sin(\phi-\alpha)$. Thus $\mathrm{Exp}_T(\lambda_0)=Q(T)$ for every $T$. The equilibrium condition in the result is precisely constant heading by uniqueness. In that case $|p(T)|=T$ proves optimality for all time. Otherwise the candidate is analytic and noncollinear on **every** interval of positive length, and $|p(T)|<T$ for $T>0$.

## 2. Optimal times form a closed initial interval

For another control $u+w$ hitting the same endpoint as the candidate $u$, the relative rotation above satisfies $Y(0)=Y(T)=I$. In the matrix operator norm,
$$
\|Y(t)-I\|\le\min\left(\int_0^t |w|,\int_t^T |w|\right).
$$
Integrating $Y'=Y\widehat{R_u A w}$ gives
$$
\left|\int_0^T R_u A w\right|\le\int_0^T\|Y-I\||w|\le \tfrac14\|w\|_1^2 .
$$
The last inequality integrates $\min(s,L-s)$ over $[0,L]$ with $L=\|w\|_1$. Using $\int w=0$ and (2),
$$
E_T(u+w)-E_T(u)\ \ge\ (1/2-|b|T/4)\|w\|_2^2. \tag{3}
$$
In particular $C\ge2/|b|$ for the nonstraight branch, where $b\ne0$.

If one prefix can be shortened, the same suffix can be appended to the faster route. Let $d$ be the least travel time. Along the unit candidate $|d(Q(t))-d(Q(s))|\le |t-s|$ by reversibility, so the equality set $d(Q(t))=t$ is closed. Optimal times therefore form $[0,C]$ if $C$ is finite.

## 3. Every nonstraight candidate cuts in finite time

We prove the uniform estimate
$$
\sup_{S\in SO(3)}\big[d((\rho e_1,S))-\rho\big]\longrightarrow0\qquad(\rho\to\infty). \tag{4}
$$
The same holds in every planar direction by simultaneous planar rotation and conjugation by the corresponding vertical rotation. Here the planar $e_1$ is identified with the horizontal first axis.

### A quantitative steering construction

The following proof gives an explicit, conservative bound. For every integer $N\ge4096$, every $\rho\ge16\pi N$ and every $S\in SO(3)$,
$$
d((\rho e_1,S))\le \rho+16\pi/N. \tag{4a}
$$
Use $x$ as parameter, with velocities $(1,f(x))$, and reparametrize by length afterwards. Set $X=-e_2$ and $W(x)=R(x)\exp(-x\widehat X)$. Then
$$
W'=W\left[f(x)(e_1\cos x+e_3\sin x)\right]_\times .
$$
Write $E_j(a)=\exp(a\widehat{e_j})$. In a block of $N$ full periods take $f=a\cos x/(\pi N)$, with $|a|\le2\pi$. The block has zero net transverse translation and excess length at most $\int f^2/2=a^2/(2\pi N)$. The integral of the interaction-frame generator over one period is $(a/N)\widehat{e_1}$. With sine instead of cosine, it is $(a/N)\widehat{e_3}$.

For a rotation flow $V'=V K$, $V(0)=I$, with $L=\int\|K\|$, one has $\|V_{\rm end}-I-\int K\|\le L^2/2$ by integrating twice and using orthogonality. Apply this to one period ($L=4|a|/(\pi N)$) and the ideal constant generator ($L=|a|/N$). By telescoping the $N$ orthogonal factors, the block error relative to $E_1(a)$ or $E_3(a)$ is at most
$$
\frac{(16/\pi^2+1)a^2}{2N}\le \frac{32+2\pi^2}{N}<\frac{52}{N}.
$$

Use three blocks to approximate $D=S\exp(-\rho\widehat X)$ by an $E_1 E_3 E_1$ Euler factorization with angles bounded by $2\pi$. Such angles exist since the first two rotations can send $e_1$ to any unit vector and the remaining factor fixes $e_1$. The next five blocks implement, to the above accuracy, the product
$$
L(s)=E_1(s_1)E_3(\pi/2)E_1(s_2)E_3(-\pi/2)E_3(s_3)
=E_1(s_1)E_2(s_2)E_3(s_3)
$$
for $|s|\le1/4$. Use $f=0$ for the remainder of the translation. Denote the actual interaction-frame rotation by $W_N(s)$. It depends continuously on $s$. Put $H(s)=D^T W_N(s)$. Then $\|H(s)-L(s)\|\le416/N$. The same second-order estimate on the last three ideal axis rotations gives
$$
\|H(s)-I-\widehat s\|\le 416/N+\tfrac12(|s_1|+|s_2|+|s_3|)^2
\le 416/N+3/32<1/4 .
$$
Define $\widehat{\kappa(s)}=(H(s)-H(s)^T)/2$. As taking the skew part does not increase the operator norm, $s\mapsto s-\kappa(s)$ maps the closed radius-$1/4$ ball strictly inside itself. A Brouwer fixed point has $\kappa(s)=0$. There $H$ is symmetric, belongs to $SO(3)$ and satisfies $\|H-I\|<1/2$, hence $H=I$. This yields the **exact** target, including zero net transverse translation. Summing eight excess lengths proves (4a). In particular (4) follows by using $N=\lfloor\rho/(16\pi)\rfloor$ for large $\rho$.

For a nonstraight candidate choose $t_0>0$ and $g=t_0-|p(t_0)|>0$. For every later $t$, $t-|p(t)|\ge g$. Choose $N\ge4096$ with $16\pi/N<g$ and set $\rho_0=16\pi N$. At radii $\rho\ge\rho_0$, (4a) supplies a strict saving. For $\rho<\rho_0$, travel to $\rho_0$ along the indicated direction and return straight by $\rho_0-\rho$, choosing the orientation at the turn to compensate for this last rotation. This reaches every desired pose at radius $\rho$ in time at most $2\rho_0+16\pi/N$. At $\rho=0$ use any direction. Thus any $t>\max(t_0,2\rho_0+16\pi/N)$ is strictly post-cut. This covers even trajectories that become asymptotically straight.

## 4. An explicit compact search for minimizing competitors

Fix a rational $T>0$ and let $(p_*,R_*)=Q(T)$, $\Delta_*=\|R_*-\exp(\widehat{A p_*})\|$ in operator norm. For $0<T<C$ we have $\Delta_*>0$, since otherwise straight rolling reaches this endpoint in time $|p_*|<T$.

For **any** solution of (2) with $\sigma\le1$ hitting this endpoint, if $\Delta_*>0$ then
$$
|\lambda|\le \max\{4,\ 400(1+T)^4/\Delta_*^2\}. \tag{5}
$$
To prove this, suppose $L=|\lambda|>4$, put $\varepsilon=1/L$, $(a',b')=\lambda/L$ and $w(t)=R(t)^Tb'$. Then $|a'+A^T w|\le\varepsilon$ and $|b'|\ge1/2$ (otherwise $|a'|-|b'|>1/4$). The horizontal part of $w$ differs from that of $b'$ by at most $2\varepsilon$. Their squared third components differ by at most $4\varepsilon$. If signs agree the difference of third components is at most $2\sqrt{\varepsilon}$. If they differ, there is an intermediate zero, and comparison with this zero gives a bound $4\sqrt{\varepsilon}$ on the difference. Here the horizontal difference estimate holds between **any** two times. Thus, with $n=b'/|b'|$,
$$
|R(t)^T n-n|\le10\sqrt{\varepsilon}.
$$
Integrate $(R^T n)'=-Au\times R^T n$ and replace $R^T n$ under the integral by $n$. The primitive $P(t)=\int_0^t (I-nn^T)Au$ then satisfies
$$
\sup|P|=\sup |(A p(t))\times n|\le 10(1+T)\sqrt{\varepsilon}=:D .
$$
Set $U(t)=\exp(\widehat n\,n^T A p(t))$. We have $(RU^T)'=R\widehat{P'} U^T$. Integrating by parts using $\|R'\|,\|U'\|\le1$ yields $\|R(T)-U(T)\|\le (1+2T)D$. Exponentiation is 1-Lipschitz on skew matrices in operator norm, by integrating the product of two orthogonal flows with opposite times. Therefore $\|U(T)-\exp(\widehat{Ap_*})\|\le D$. Combining gives $\Delta_*\le20(1+T)^2/\sqrt L$, proving (5).

A positive rational lower bound on $\Delta_*$ can use any single entry of the mismatch matrix whose interval excludes zero. This avoids deciding whether the norm is zero. Only strictly pre-cut times need this search to succeed.

## 5. No singular shooting derivative strictly before the cut

We give the argument because compactness alone would not allow the lower test to isolate a root. Fix $0<T<C$ and $T<S<C$. Any second minimizing prefix at $T$ could be followed by the candidate tail to $S$. The concatenation is regular by its noncollinear tail and minimizes energy on $[0,S]$. It satisfies (2) and is analytic. Agreement on the tail forces agreement on the whole interval, by analyticity. Since (1) is onto at $T$, the multiplier of this prefix is also unique. In particular the known $\lambda_0$ is the only root of $\mathrm{Exp}_T(\lambda)=Q(T)$ of speed at most one.

For a self-contained proof of nonsingularity, take endpoint coordinates at each horizon $H=T,S$ given by translation difference and the vector logarithm of $R_{\rm end} R_u(H)^T$ near identity, with $u$ the reference candidate. Write $f_H$ for this coordinate endpoint map. Its derivative at $u$ is (1). Define
$$
\mathcal B_H(w,z)=\langle w,z\rangle_{L^2[0,H]}-
\lambda_0\cdot f_H''(u)[w,z].
$$
On the kernel of $D_S(u)$, $\mathcal B_S$ is positive semidefinite. In fact every kernel variation is tangent to a feasible twice differentiable variation, using five correcting directions and the implicit function theorem. The constrained second derivative of energy is exactly this quadratic form.

Suppose $d\mathrm{Exp}_T(\lambda_0)\eta=0$, and let $w$ be the derivative of the controls of (2) on the prefix in direction $\eta$. Then $D_T w=0$. Differentiating stationarity along this family gives
$$
\mathcal B_T(w,z)=\eta\cdot D_T z\qquad\text{for every prefix variation }z. \tag{6}
$$
In detail, (2) states stationarity in spatially trivialized endpoint coordinates. Passing to the fixed chart $f_T$ multiplies the endpoint differential by a smooth matrix depending only on the final point, equal to identity at the reference point. This matrix has zero derivative along the family at zero because $D_T w=0$. Hence differentiating in the fixed chart gives (6).

Extend $w$ by zero on the tail, calling it $\bar w$. A fixed tail cancels out of the relative endpoint chart by the group product. Thus $D_S\bar w=0$ and $\mathcal B_S(\bar w,\bar w)=\mathcal B_T(w,w)=0$. Positivity on the kernel gives $\mathcal B_S(\bar w,z)=0$ there by polarization. Since $D_S$ is onto, this functional factors as $\mu\cdot D_S z$ for some $\mu$. On variations supported on the tail, the mixed endpoint term vanishes because the first-order prefix endpoint variation is zero and the full endpoint is a smooth product of prefix and tail endpoints. The mixed energy term vanishes by disjoint support. Tail variations alone map onto all five dimensions by (1) and noncollinearity. Therefore $\mu=0$. Applying this to prefix variations and using (6) gives $\eta=0$ by surjectivity of $D_T$. This proves nonsingularity without any assertion about the cut point itself.

## 6. Two finite certificate searches

The following are searches over finite rational data. A test of a strict inequality uses successively refined enclosures. Run all trials fairly, never waiting forever on one borderline equality. Only the first search uses normal shooting.

### LOWER(T)

1. Find a positive rational lower bound on $\Delta_*$. Use (5) to enclose all relevant multipliers in a closed rational cube, with slack to contain $\lambda_0$ in its interior.
2. Find an open rational sub-box $V$ containing $\lambda_0$ and a linear projection $\Pi$ selecting five coordinates of $(p,R)$ in $\mathbb R^{12}$, with rational invertible matrix $M$ such that
$$
\sup_{\overline V}\|I-M\,d(\Pi\mathrm{Exp}_T)\|_\infty<1 .
$$
Here the matrix norm is induced by the maximum norm. By the mean value integral on the convex box this implies injectivity there. The candidate is a known root of speed one.
3. Cover the rest of the cube by finitely many rational boxes. On each, certify either $\sigma^2>1$ or that some ambient component of $\mathrm{Exp}_T-Q(T)$ is bounded away from zero. Equivalently subdivide the whole cube until every closed cell is contained in $V$ or admits one of the two exclusions.

A successful test proves $T\le C$. If a faster path existed, a minimum-energy competitor would exist at this horizon. Since the target is outside $\mathcal S$, it is regular and satisfies (2), with speed strictly below one. Steps 1–3 exclude it. For $0<T<C$, Step 1 succeeds by Section 4. Section 5 gives a nonsingular minor at the candidate, so an inverse approximation and small box in Step 2 exist. By uniqueness in Section 5, every point outside $V$ admits one strict exclusion. Compactness gives a finite subdivision with the indicated properties. This proves termination on the required side.

### UPPER(T)

Enumerate piecewise constant controls on uniform meshes of $[0,T]$, with rational values, and five rational piecewise constant perturbations on the same mesh. Allow the five perturbation coefficients $z$ to range over a closed rational box $B$ with nonempty interior. The cost is a quadratic polynomial. For endpoint $(p_z,R_z)$ set $V_z=R_z R_*^T$ and let $g(z)$ consist of $p_z-p_*$ and the three entries above the diagonal of $V_z-V_z^T$. Require the following three strict tests on $B$.

- $E_T<T/2$ throughout the box.
- $\operatorname{tr}(V_z)>1$ throughout the box. This excludes every nonidentity symmetric element of $SO(3)$.
- For a rational invertible $5\times5$ matrix $M$, the map $z\mapsto z-Mg(z)$ is a contraction mapping $B$ into its interior. One may use a cube of radius $h$ about $z_0$ and test $\sup_B\|I-Mg'\|_\infty<\kappa<1$ and $\|M g(z_0)\|_\infty<(1-\kappa)h$ for rational $\kappa$.

The fixed point yields both exact endpoint equalities and a strict saving, so $T>C$. To show termination whenever $T>C$, take a strictly shorter path, append a short noncollinear out-and-back loop returning to the same pose, and keep the total time below $T$ by using the available slack. Pad with rest. This gives a regular control at the exact target with energy strictly below $T/2$, even if the original shortcut was singular. Choose five variations with invertible endpoint derivative. The skew coordinates used here have invertible orientation derivative at identity. Approximate the base control and these five directions in $L^2$ by rational step functions on common uniform meshes. Their five-parameter maps converge in $C^1$ on a small fixed cube by smooth dependence. Choose an approximate rational inverse and small cube for the original regular solution at $z=0$, where the third test has strict slack. Both it and the first two strict tests survive close approximations. Thus a finite certificate will be found.

### Implementation of the enclosure primitives

The step-control endpoint is a finite product of rotation exponentials with elementary derivatives. It can also be enclosed by power series with geometric remainder bounds after subdivision. For (2), include the variational equations of its twelve coordinates with respect to the five parameters. The enlarged vector field is polynomial in the state and parameters. On the exact trajectory $\|R\|=1$, the position is bounded by $T(|a|+|b|)$ and the linear sensitivities are bounded on each compact parameter box by the elementary Grönwall estimate. A concrete converging enclosure method is as follows.

Use the maximum norm on all scalar entries. Include the constant parameters as state variables. For a rational center and step $h$, take a rational enclosing tube of radius one around the center and bound the field, Jacobian and second time derivative $Df\,f$ there by $F,L,K$ using polynomial interval arithmetic. For incoming error radius $e$ require $e+hF<1$. Advance the center by Euler and the error by $(1+hL)e+h^2K/2$, adding any outward rounding error. Restart with smaller mesh and input boxes on failed containment. On a fixed compact family the exact trajectories, their unit neighborhoods and field bounds are uniformly bounded. Hence the errors tend to zero with the initial radii and time mesh by iteration of this recurrence, using exact rational centers or rounding errors $O(h^2)$ per step. Parameter boxes may be subdivided again just to verify a supremum on the original box. This supplies all strict tests without an exact-real equality oracle on the nonstraight branch.

The mathematical enumeration may use these primitives with exact rational outward enclosures. In particular, for fixed time, a fixed compact parameter cube and arbitrarily small prescribed interval width, sufficiently small input boxes and Euler steps suffice uniformly. Any closed cube may be partitioned into such boxes while retaining the same center map $M$ for the entire injectivity test. The software uses the higher-order enclosures described in [solver-notes.md](solver-notes.md).

## 7. Rule returning the cut time

Use the exact equilibrium test at the start. Otherwise enumerate all positive rational $T$ and run both searches in Section 6 by dovetailing, retaining $0$ as an initial lower bound. Output any certified pair $l<h$ with $h-l<2^{-n}$. For example, at round $k$ allow the first $k$ rational horizons and the first $k$ finite certificate descriptions for each search, with up to $k$ computational steps for each. This slow enumeration is sufficient for the proof.

By Sections 2–3, $0<C<\infty$. By Sections 5–6 the two tests succeed for every rational strictly on their respective sides. Density of the rationals proves finite termination for each $n$. Neither test is required to terminate at $C$. Equivalently on this branch,
$$
C=\sup\{T\in\mathbb Q_{>0}:\mathrm{LOWER}(T)\text{ succeeds}\}
=\inf\{T\in\mathbb Q_{>0}:\mathrm{UPPER}(T)\text{ succeeds}\}.
$$
The prefix and closure argument proves global minimality through this time and failure for every longer segment. This is an approximation algorithm with an error guarantee, not a claim of a closed form for the first Maxwell time.

## 8. Why the straight branch must be distinguished

Here is an explicit test family. Set $r=25$, $\alpha=c_0=0$, $\theta_0=\varepsilon$, and $T=2\pi$. At $\varepsilon=0$ we have $C=\infty$. For $0<|\varepsilon|\le10^{-4}$ we prove
$$
1/13\le C<2\pi. \tag{7}
$$
The left bound follows from (3) and $|b|\le26$. For the right bound use the six-dimensional space of variations $w=(0,f)$ with $f$ a linear combination of $\sin nt,\cos nt$ for $n=2,3,4$. For the candidate at each $\varepsilon$, put $g(t)=R_u(t)e_1 f(t)$. The stationary second form in the spatial logarithm chart is
$$
\mathcal B_T(w,w)=\int f^2-b\cdot\int_{s<t}g(s)\times g(t)\,ds\,dt .
$$
Indeed the second-order term of the logarithm of the relative rotation is half the ordered commutator integral, by expanding $Y'=Y\widehat g$ with a scalar variation parameter to second order. At zero, $b=24e_2$ and $R_u(t)e_1=(\cos t,0,\sin t)$. The form is then
$$
\int f^2+24\int_0^{2\pi} f(t)\int_0^t\sin(t-s)f(s)\,ds\,dt .
$$
On a frequency $n$ the inner convolution is the input divided by $1-n^2$ plus a frequency-one correction, since it solves $y''+y=f$ with zero initial data. Orthogonality gives eigenvalues $(n^2-25)/(n^2-1)\le-3/5$ relative to the $L^2$ norm on these six directions.

Pendulum energy gives $|\theta(t)|\le|\varepsilon|$ on this branch. Thus $|b-b_{\rm straight}|\le|\varepsilon|$ and $\|R_u(t)-R_{\rm straight}(t)\|\le T|\varepsilon|$ by the relative rotation equation. The change of the quadratic form on this space is at most
$$
(T/2)(1+48T)|\varepsilon|\int f^2< (3/5)\int f^2
$$
for nonzero $f$, using $T<7$ and Cauchy-Schwarz. The form stays negative definite there. The endpoint differential has only five rows, so this space contains a nonzero kernel vector. For nonzero $\varepsilon$ the candidate is regular. The necessary second-order condition proved at the beginning of Section 5 would be violated by that vector if the arc were minimizing. Hence the candidate fails at $2\pi$, and closedness gives the strict bound (7). The argument does not apply the regular constrained second-order condition to the straight arc.

In particular $C/(1+C)$, with value one at infinity, is discontinuous at this straight input. A uniform algorithm using only arbitrarily accurate rational approximations at every input would have to be continuous there. Indeed a finite successful run on zero using approximation answers with strict error slack could be repeated with the same answers at sufficiently small nonzero $\varepsilon$, contrary to (7) for a sufficiently fine requested output. This explains the exact case distinction in the theorem.

## 9. An exact curved example, including both lifts

For $r=0$ and $|c_0|=1/\sqrt3$, with arbitrary initial heading, the cut time is
$$
C=\pi\sqrt3 .
$$
By rotation of coordinates it suffices to consider the two controls
$$
u_+(t)=(\cos ct,\sin ct),\qquad u_-(t)=(-\cos ct,\sin ct),\qquad c=1/\sqrt3 .
$$
They have angular velocities $c_+=c$, $c_-=-c$ respectively, and both integrate at $T=\pi\sqrt3$ to $p=(0,2\sqrt3)$. Their orientations are
$$
R_\pm(t)=\exp(t[\ A u_\pm(0)+c_\pm e_3\ ]_\times)\exp(-t c_\pm\widehat{e_3}).
$$
Differentiating the product verifies the order of the factors in the given convention. The first factor turns by $T\sqrt{1+c^2}=2\pi$, and the second by $\mp\pi$ about the vertical. Thus both final orientations equal $\operatorname{diag}(-1,-1,1)$.

In fact this orientation alone needs time at least $T$. For any competing control of duration $s>0$, lift its rotation from identity to a unit quaternion $q(t)$ with $q(0)=1$. We have $q'(t)=\tfrac12 q(t)\,(0,Au(t))$ in pure-vector quaternion notation, where the product on the right is quaternion multiplication of $q(t)$ by the pure quaternion with vector $Au(t)$. The terminal quaternion is either $\mathbf k$ or $-\mathbf k$. Choose the matching sign $\xi=\pm1$ so that
$$
\widetilde q(t)=q(t)\exp(\xi\mathbf k\,\pi t/(2s))
$$
ends at $-1$. This curve on the unit three-sphere joins antipodes. Its speed is $\tfrac12\sqrt{|u|^2+(\pi/s)^2}$ because conjugation by the vertical spin preserves horizontality of $Au$. Its length is therefore at most $\tfrac12\sqrt{s^2+\pi^2}$ and at least $\pi$. Hence $s\ge\pi\sqrt3$. This handles either possible lift of a competitor.

The two semicircles are thus minimizers with distinct initial directions reaching the very same pose. Section 5 rules out such multiplicity strictly before the cut of either arc. This proves the exact claim, including failure for every longer segment.

## Relation to the literature

- [Jiachen Li, problem statement and acceptance discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/691) fixes the orientation convention and asks for a formula or a proved rule.
- [Yu. Sachkov, survey](https://www.mathnet.ru/php/archive.phtml?jrnid=rm&option_lang=eng&paperid=10063&wshow=paper) and [A. Mashtakov and A. Popov, arXiv:1208.3328](https://arxiv.org/abs/1208.3328) discuss the optimal rolling problem and Maxwell-time techniques. The two searches above do not require that any particular symmetry list be exhaustive.
- [U. Boscain and F. Rossi, arXiv:0709.3997](https://arxiv.org/abs/0709.3997) is relevant background for the orientation-only metric. Section 9 gives its own lower-bound argument with the precise speed normalization used here.

No priority is claimed for the individual geometric facts. The proposed answer is the terminating global rule with an explicit infinity criterion. The implementation includes an exhaustive search and faster sufficient tests, without a practical complexity guarantee. It does not classify every stratum of the cut locus.
