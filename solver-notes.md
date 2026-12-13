# PC-90033 · implementation and additional certificates

The [main proof](proof.md) establishes a rule independently of the software. This appendix specifies the tests actually used by the implementation. All inequality decisions in the certificate reader are made on exact rationals or outward enclosures. Ordinary numerical shooting only supplies candidate data.

## A. Coordinates and rigorously enclosed trajectories

Scale a trial horizon $T$ to $[0,1]$. Multiplying a control and its two multipliers by $T$ has this effect in (2). The budget for the squared $L^2$ norm on this new interval is $T^2$. Conjugating by a rotation about $e_3$ removes $\alpha$ without changing cost or feasibility. Write $q$ for the unit quaternion lifting $R$, starting at $1$. Both $q_*$ and $-q_*$ represent the desired final orientation. A three-vector used as a quaternion is pure imaginary. The shooting coordinates are
$$
x=(u_1(0),u_2(0),a_1,a_2,c(0)),\quad
b=A(u(0)-a)+c(0)e_3,\qquad \sigma=|u(0)|.
$$
These are related to the five scaled multipliers by an invertible linear map. The candidate has $x=(T\cos\theta_0,T\sin\theta_0,Tr,0,Tc_0)$. The equations are
$$
u'=c(-u_2,u_1),\quad c'=a_2u_1-a_1u_2,\quad
q'=\tfrac12 q\,Au,\quad p'=u,\quad a'=0 .
$$

The validated Taylor integrator in `solver/rigor.py` includes derivatives with respect to $x$ on request. The invariants $|u|=\sigma$, $|q|=1$ and $c^2-2a\cdot u=\mathrm{const}$ bound the absolute value of every base state component by
$$
M=\max(1,\sigma,|a_1|,|a_2|,\sqrt{c(0)^2+4\sigma |a|}).
$$
Indeed $|p|\le\sigma$. Take an upper enclosure for $M$ on a box. Every equation is a sum of quadratic products with sum of absolute coefficients at most two, adjoining the constant one for linear terms. For Taylor coefficients at any step, induction on the coefficient recurrence gives
$$
|z_i^{[n]}|\le M(2M)^n,\qquad
|\partial z_i^{[n]}|\le D(n+1)(2M)^n
$$
where $D\ge1$ bounds the incoming sensitivity components. The first estimate follows by summing $n+1$ products and dividing by $n+1$. For the derivative, the two product-rule contributions at indices $j,n-j$ have factors $j+1,n-j+1$, summing to $n+2$. These convergent series solve the ODE by coefficient comparison and uniqueness. At step length $h$, $\rho=2Mh<1$, and degree $d$, add absolute remainder radii
$$
M\frac{\rho^{d+1}}{1-\rho},\qquad
D\rho^{d+1}\frac{(d+2)-(d+1)\rho}{(1-\rho)^2}.
$$
The code uses at least $10M$ substeps rounded up to a multiple of the sample count. Exact coefficients are enclosed using Arb arithmetic. A box that cannot be resolved is subdivided or left undecided. In particular the computed sum of squares is intersected with its known nonnegative range before taking a square root.

## B. Faster lower bounds covering both lifts

For **any** auxiliary normal solution $y$ on the normalized interval write $q_y(t),p_y(t),a_y,b_y,\sigma_y$ for its data. Define $G(t)=q_y(t)^{-1}\exp(tb_y/2)$. Then
$$
G'=-\tfrac12 h_y G,\qquad h_y= A a_y-(R_y^T b_y)_3e_3.
$$
Indeed the horizontal part of $R_y^T b_y$ is $A(u_y-a_y)$. For any competing $v$ with final position $p_*$ and quaternion $s q_*$, $s\in\{1,-1\}$, the curve $q_v G$ goes from $1$ to
$$
s q_* q_y(1)^{-1}\exp(b_y/2).
$$
Its speed is $|Av-h_y|/2$. Let $d_s$ be the spherical distance between those unit quaternions, equal to the arccosine of the real part of the displayed endpoint. Cauchy-Schwarz and expansion of the square give
$$
\int |v|^2\ \ge\ 4d_s^2+2a_y\cdot p_*-\int|h_y|^2
=\sigma_y^2+2a_y\cdot(p_*-p_y(1))-|b_y|^2+4d_s^2. \tag{A}
$$
For the last identity use $q_yG=\exp(tb_y/2)$, of constant speed $|b_y|/2$, without requiring it to minimize.

- On the candidate lift take the candidate itself for $y$. If $|b_*|\le2\pi$, $d_+=|b_*|/2$, so the right side is exactly $T^2$.
- On the other lift, when $T<\pi$, a faster path is impossible because it and the candidate would give a curve of length less than $\pi$ joining antipodes in $S^3$. Otherwise choose an auxiliary $y$ and certify the right side of (A) strictly greater than $T^2$ for $s=-1$.
- The test `short` instead uses (3) directly. The tests `sphere` and `dual` enforce **both** lift conditions. A failed sufficient condition is inconclusive. The six-mode and straight-translation tests use Sections 8 and 3 of the main proof.

Equation (A) applies to arbitrary measurable competitors. The auxiliary initial data need not give an exact second root. The search in `fast.py` tries to find a nearly equal-length crossing on the opposite lift and proposes rational data at two nearby times. The square-root, inverse-cosine and norm computations that accept the lower bound use ball enclosures in `certify.py` and `rigor.py`.

## C. Correcting an approximate shortcut to the exact endpoint

The shortcut seed $v$ is a normal arc or a step control on $[0,1]$, and $\sigma=\|v\|_2<T$. Write $Y=q_v(1)q_*^{-1}$ with a choice of sign to make its real part positive. Keep that sign fixed throughout the correction. Let
$$
f(v)=(p_v(1)-p_*,2\operatorname{Im} Y),\quad
\delta=\|f(v)\|,\quad \epsilon=|Y-1|.
$$
An exact zero suffices since a real unit quaternion is $1$ or $-1$.

At the $m$ left mesh nodes $t_j=j/m$, form the $5\times2m$ matrix $D$ with blocks $\binom{I_2}{R_v(t_j)A}$. If $DD^T$ is invertible, set
$$
P=D^T(DD^T)^{-1},\quad
\beta\ge\sqrt{\operatorname{tr}((DD^T)^{-1})},\qquad L=\sqrt m\,\beta .
$$
Thus $DP=I$ and $\|P\|_{\rm op}\le\|P\|_F\le\beta$. Take disjoint windows $[t_j,t_j+h^2]$ with $mh^2<1$. The linear operator $W$ assigns to $z\in\mathbb R^5$ a step control equal to block $j$ of $Pz$ divided by $h^2$ on each window, zero elsewhere. Then $\|Wz\|_1\le L|z|$, $\|Wz\|_2\le\beta |z|/h$.

The spatial derivative in (1) gives the first variation of twice the imaginary part as $\operatorname{Im}((\int R_v A w)Y)$. On replacing $Y$ by $1$ the error is at most $\epsilon\|w\|_1$. Replacing the orientations in the windows by their left samples costs at most $\sigma h\|w\|_1$ by Cauchy-Schwarz. Hence
$$
\|I-Df(v)W\|\le(\epsilon+\sigma h)L .
$$
The second derivative of $f$ in directions $w_1,w_2$ has norm at most $\frac12\|w_1\|_1\|w_2\|_1$ at every base control. To see this, differentiate the ordered integral expansion of the relative quaternion twice. The two ordered products partition the square of integration after swapping the variables in one integral. Each insertion has factor $1/2$ and taking twice the imaginary part costs a factor two. The translation component is linear.

For a positive radius $\rho\ge2\delta$, verify
$$
(\epsilon+\sigma h)L+\tfrac12L^2\rho<1/2,\qquad
\sigma+\beta\rho/h<T . \tag{B}
$$
Then $z\mapsto z-f(v+Wz)$ is a contraction of the closed radius-$\rho$ ball into itself, since its value at zero has norm $\delta$. The fixed point gives an exact pose and a strict energy saving. This justifies the upper test even when the seed has a nonzero residual. The software takes $h$ at most $1/(2m+16(1+\sigma)L)$ using a positive lower endpoint of the interval for this reciprocal.

**Completeness of the polygon version.** For a strictly post-cut time, use the regular shorter control with slack from Section 6 of the main proof, after time rescaling. Its derivative is onto. Thus the integral of the continuous matrix field $D(t)D(t)^T$, with $D(t)=\binom{I_2}{R_v(t)A}$, is positive definite. For some fixed sufficiently fine uniform mesh the sum at the sampling nodes is positive definite as well. Keep this mesh **fixed** for the correction, while taking arbitrarily fine dyadic-valued polygon approximations of the control.

The code permits a separate number of samples that divides the number of polygon pieces. Approximate on uniform meshes with piece counts tending to infinity through multiples of the fixed sample count. Dyadic step functions on these meshes are dense in $L^2$. Uniform state convergence preserves the positive definiteness at the fixed nodes, so $\beta,L$ stay bounded and $h$ stays bounded below. Residuals and the required correction radius tend to zero, while the energy slack persists. Therefore a finite polygon satisfying strict (B) exists. This is the variant of UPPER used in the exhaustive implementation.

## D. Global lower test and schedule

For coverage, `cover.py` first bounds the shooting coordinates. An entrywise mismatch of the terminal rotation from straight rolling gives a lower bound $g>0$ for $\Delta_*$ in (5). The code rounds strictly outwards from $T$ for the two initial velocity coordinates and $T(4+400(1+T)^4/g^2)$ for the other three. It never accepts a certificate-supplied compactness bound. A trial includes a local radius $2^{-j-1}$, a precision and a node allowance.

On the local box about the candidate the code demands positive dot product with the target quaternion, excluding the opposite sign. For the lifted six-component endpoint map $(p,q)$ let $J$ enclose its $6\times5$ derivative there. With $C$ the midpoint matrix and $M=(C^TC)^{-1}C^T$, the sufficient test is $\|I-MJ\|_\infty<1$ (maximum absolute row sum). The lift is locally a diffeomorphism in rotation coordinates, and initial-data coordinates are linearly equivalent to the multipliers. Thus this left inverse exists and the test succeeds on sufficiently small boxes at strictly pre-cut times by Section 5 of the proof. It gives injectivity by integrating the derivative along line segments.

Start a binary partition at the entire compact box. A cell can be discarded if it lies strictly inside the local box, has speed strictly greater than $T$, fails a necessary momentum equation, misses the terminal position, or misses **both** quaternion signs. The momentum test follows from $c'=a_2u_1-a_1u_2$ and $c=(R^T b)_3$:
$$
(R_*^Tb)_3=c(0)+a_2p_{*,1}-a_1p_{*,2}.
$$
A failed integration enclosure never excludes a cell. Otherwise split the longest edge and check both children. A positive verdict requires an empty pending stack. Hitting the cap is inconclusive.

In `search.py --complete` the exhaustive part of the algorithm visits all triples of nonnegative integers in order of their sum. The first codes every positive dyadic horizon. The second codes both a local box radius and a polygon with an independent sample count. The third increases the enclosure order, precision, step allowance and node budget without bound. Decoding $i+1=2^d(2j+1)$ gives every pair $(d,j)$, so the repeated pairing in `vectors` covers every finite dyadic polygon. There is a preliminary closed-circle hint, and optional numerical hints may be disabled by `--no-scout`. They do not enter the acceptance logic.

To see why finite certificates suffice, fix one strictly pre-cut dyadic horizon. The entry gap is bounded below on sufficiently accurate trials, so the root cubes remain bounded. With a fixed sufficiently small local radius there is strict slack for injectivity on a neighborhood and on the candidate's containment. On the remaining compact domain the strict coordinate or speed exclusions, together with the local interior, form an open cover. Longest-edge splitting gives vanishing diameters. Uniformly fine cells therefore suffice. The multiple shooting parameters and the precision are not tied to shrinking the successful local box. In the Taylor version the number of time steps on a compact parameter set is bounded for fixed sample count. As cell widths shrink and precision and degree increase, the Taylor enclosures converge locally: for finite partial sums use continuity of interval operations, and the tails are uniformly geometric with ratio at most $1/5$. More explicitly, on any sufficiently small cell the absolute endpoints at each fixed integration step are bounded by $2M$ for the base components, by continuity and the bounds in A. Applying the same coefficient majorant with $2M$ bounds the absolute interval series tails by a geometric series with ratio at most $2/5$, including the linear factor in the sensitivity bound. This permits induction over the finitely many integration steps. The argument is in the arbitrary-precision arithmetic model. The main proof also provides a purely rational Euler alternative.

Strictly post-cut times have a polygon certificate by C. Thus the schedule eventually certifies bounds straddling the cut as tightly as requested, in the ideal unbounded-resource model. Practical costs of pairing, box subdivision and interval wrapping can be prohibitive. The default mode is budgeted, and a failure to prove the requested width produces `UNRESOLVED` with exit code 2.

## E. Independent checks and limits

The principal certificate checker uses [python-flint Arb](https://python-flint.readthedocs.io/en/latest/arb.html). `integer_check.py` uses only standard Python. It separately verifies the two archived dual/correction certificates for the noncircular example with $r=1/125,\theta_0=1/10,c_0=11/20$. The second implementation uses signed integer endpoints in units of $2^{-224}$, 128 fixed steps, degree 55 and $M=16$. The invariant in A applies because it checks $\sigma<6$, $|a|<5$ and $|c(0)|<5$. It reconstructs curvature from the planar coordinates. Scalar trigonometric values use degree-99 Taylor truncation with absolute error at most $4^{100}/100!$ for arguments of magnitude at most four. A Machin lower bound proves $\pi>3.14$. The angle in (A) is bounded from below by confirming a cosine inequality on that monotonicity interval. For (B) it uses eight samples, $h=1/40000$, an adjugate bound $\beta<100$, $L<300$ and $\rho=2\delta+10^{-27}$. The primary checker uses twelve samples and an interval matrix inverse.

The generic box routine was exercised on controlled subdomains including the true root, the two-sign exclusion test, each pruning type, and a cap that must fail closed. A complete traversal of the very large global box on a nontrivial example has **not** been benchmarked to completion. The tight noncircular brackets use (A) over the whole competitor class and (B), so they require no conjecture about unvisited boxes. The scripts do not machine-formalize the universal theorem.
