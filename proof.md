# A three-component equilibrium test and two-sided bounds for PC-90024

Zongzheng Zhang · Tsinghua University · 13 December 2026

## 1. Claim and setting

For the static continuum supremum defined in [Walter Lehn's PC-90024](https://github.com/OpenRSI-Foundation/physics-commons/issues/609), with Poisson ratio 0.3, the proposed computer-assisted bounds are

| Friction | Lower $c$ | Upper $u$ | Exact relative width $(u-c)/c$ |
|---|---:|---:|---:|
| 0.20 | 4.3044 | 4.31730 | $129/43044$ |
| 0.22 | 4.1682 | 4.18070 | $125/41682$ |

Both ratios are less than $3/1000$ and hence satisfy the requested $5/1000$ threshold in **(c)**. All displayed endpoints are exact decimals. This resolves the stated accuracy objective, subject to the arithmetic contract and independent review. We do not identify the exact optimizer or establish a dynamical shakedown theorem.

The problem defines $\Sigma=\mathbb R\times(0,\infty)$ and the admissible class of symmetric $L^2(\Sigma)$ fields by
$$
\int_\Sigma\sum_{i=x,y,z}(\rho_{iy}\partial_y v_i+\rho_{iz}\partial_z v_i)\,dy\,dz=0
\quad \text{for every } v\in C_c^\infty(\overline\Sigma;\mathbb R^3).
$$
We take the given continuous unit-load elastic field as part of the problem. Write
$$
D(S)=\left((S_{xx}-S_{yy})/2,\ (2S_{zz}-S_{xx}-S_{yy})/(2\sqrt3),\ S_{xy}, S_{xz}, S_{yz}\right).
$$
Direct expansion gives $\|D(S)\|^2=J_2(S)$. Put $E(x,y,z)=D(\sigma^{el})$, $r=D(\rho)$, $m(\rho)=\operatorname{ess\,sup}_{(y,z)\in\Sigma}\sup_{x\in\mathbb R\cup\{\infty\}}\|E+r\|$. Here $E(\infty,y,z)=0$. The desired quantity is $\sup_\rho 1/m(\rho)$.

Reflection in $y$ conjugates stress by $\mathrm{diag}(1,-1,1)$ and reflects the argument. This preserves the weak identity by change of variables and preserves the cost by symmetry of the elastic tensor. Averaging a field with its reflection preserves admissibility and cannot increase the cost, by convexity. We can test only symmetric fields in proving the upper bound and provide an explicit symmetric example for each lower bound.

## 2. Upper bound by a transverse stream function

Take two compactly supported functions on the closed transverse half-plane. Let $U$ be even in $y$ and Lipschitz, and $W$ odd in $y$ with Lipschitz continuous first derivatives. Set
$$
 v=(U,W_z,-W_y).
$$
The admissibility identity extends to this test by $W^{1,2}$ continuity of the pairing. For example, reflect each component evenly across $z=0$, mollify the compactly supported extension and restrict to the half-plane. Normal traces of $\rho$ on interior curves are never used. The transverse divergence of the test vanishes a.e., eliminating the uncontrolled pressure part.

On the positive half of the transverse plane define
$$
 d=(-W_{yz},-\sqrt{3}W_{yz},U_y,U_z,W_{zz}-W_{yy}).
$$
Then
$$
 d\cdot r=W_{yz}(\rho_{yy}-\rho_{zz})+(W_{zz}-W_{yy})\rho_{yz}
            +U_y\rho_{xy}+U_z\rho_{xz}.
$$
The right hand side is precisely the weak integrand. It is even in $y$ for symmetrized residuals. Thus for a rectangle $K$ containing the positive half of the support,
$$
 \int_K d\cdot r=0. \tag{1}
$$

### A pointwise separation inequality

Fix a proposed upper endpoint $u$ and put $m=1/u$. Suppose that $m(\rho)\le m$. At almost every $(y,z)$, the yield inequality holds simultaneously for all $x$, including unloading. In particular we may choose a finite family of measurable positions $x_j(y,z)$ and nonnegative weights $q_j$ locally, with $Q=\sum q_j>0$. Put $E_j=E(x_j(y,z),y,z)$ and $P=d+\sum q_j E_j$. Completing the square gives
$$
\begin{aligned}
 2d\cdot r
 &\ge 2d\cdot r+\sum_j q_j(\|E_j+r\|^2-m^2)\\
 &= Q\|r+P/Q\|^2 +\sum_j q_j\|E_j\|^2-\|P\|^2/Q-Qm^2.
\end{aligned}
$$
Consequently $d\cdot r\ge L$, where
$$
 L=\tfrac12\left(\sum_j q_j\|E_j\|^2-\|P\|^2/Q-Qm^2\right). \tag{2}
$$
Another bound, always valid, is $d\cdot r\ge -m\|d\|$ by unloading. A strictly positive sum of **lower** integrals from either bound contradicts (1). It excludes all $m(\rho)\le1/u$, so the supremum is at most $u$ even if it is not attained. The inequality works for any admitted nonnegative weights. It has no requirement on accuracy, stationarity or convergence of the optimizer.

### The exact weak tests

Each of [the 0.20 test](spline/b020.json) and [the 0.22 test](spline/b022.json) describes a tensor-product biquadratic B-spline on $K=[0,1]\times[0,17/32]$. There are 28 by 18 nonempty knot intervals. The coordinate strings are exact fractions. Append two copies of each endpoint on each side to obtain clamped quadratic knot vectors. For a coordinate list of length $n$ there are $n+1$ basis functions with zero-based indices $0,\ldots,n$. Write $n_y,n_z$ for the list lengths. Read the integer array `v` in row-major order, depth index fastest, dividing by $10^{12}$. Fill

* the first $n_y n_z$ entries into the coefficients of $U$ at $0\le i<n_y,\ 0\le j<n_z$,
* the rest into $W$ at $1\le i<n_y-1,\ 0\le j<n_z-1$.

All other coefficients are zero. Simple interior knots make the quadratic splines $C^1$ with piecewise bounded second derivatives. On the outer boundaries $y=1$ and $z=17/32$, $U=0$ and both $W$ and its gradient vanish by the last zero rows and columns. The splines therefore admit the zero extensions needed here. At $y=0$ we have $W=W_z=0$, so odd extension of $W$ is $C^1$, and even extension of $U$ is Lipschitz. The free surface $z=0$ permits unrestricted values of the test. These properties prove (1) exactly, irrespective of the numerical search.

[expand.py](spline/expand.py) forms the four rational polynomials $-W_{yz},U_y,U_z,W_{zz}-W_{yy}$ separately on each rectangle. To see the recursion, start with the unique active degree-zero function $B_{j,0}=1$ on the open knot interval. A polynomial $B_{j,k-1}$ contributes to $B_{j,k}$ and $B_{j-1,k}$ with factors $(x-T_j)/(T_{j+k}-T_j)$ and $(T_{j+k}-x)/(T_{j+k}-T_j)$, respectively, for $k=1,2$. Use $x=b+h s$ and divide each derivative by $h$. Interior side limits suffice on knot edges, which have area zero. Tensor products and differentiations use exact fractions. The code checks the conversion of every center, half-width and polynomial coefficient to relative error at most $10^{-15}$, and writes the binary64 bit patterns. The second component of $d$ is obtained by multiplying the first by the enclosed $\sqrt3$.

## 3. Validated integration and numerical outcome

The proof program is [integrate.cpp](spline/integrate.cpp) with [cert.py](spline/cert.py). It integrates on each of the 504 rectangles in normalized coordinates $[-1,1]^2$. A leaf at depth $k$ has physical area $4h_y h_z 2^{-k}$ for the original knot half-widths $h_y,h_z$. The adaptive split is always an exact bisection of one coordinate. Dyadic centers and half-widths remain exact through depth 26. Each root checks that $\sum_{\rm leaves} 2^{26-k}=2^{26}$.

The heuristic `opt` selects positions by a local support calculation for an intersection of five-dimensional balls. Its finite returned weights are converted into exact, nonnegative binary64 constants for (2). The code skips tiny weights and recomputes $Q$ with the remaining weights. Each position is a fixed binary64 $x$, the unloaded state (sentinel 10), or $x(y)=\pm\sqrt{a-y^2}$ with $a$ a fixed binary64 squared radius and a fixed sign. In the last case it verifies $a-y^2>0$ throughout the box and uses $x^2+y^2=a$ identically. This choice reduces interval overestimation near the contact rim. Numerical trigonometry in the oracle affects only which valid inequality is selected.

The polynomial entries, elastic stresses from Section 4 and all of (2) are evaluated using the affine enclosures in Section 8. The physical-coordinate evaluation uses $b=x^2+y^2+z^2-1$ and $S=\sqrt{b^2+4z^2}$. Either $t=\sqrt{(S+b)/2}, n=z/t$ or $n=\sqrt{(S-b)/2}, t=z/n$ is valid when the selected denominator is positive. The choice is made once per box. A box without sufficiently good enclosures can always be bisected or assigned the unloaded bound. In particular an ambiguous rim interval contributes an explicit lower bound to the sum.

For normalized leaf coordinates $\eta_i\in[-1,1]$ the affine result is $L=c+\ell\cdot\eta+\epsilon$ with $|\epsilon|\le e$. The linear part integrates to zero on the full leaf. Hence **the mean is at least $c-e$**. The program rounds this endpoint downward, multiplies by the enclosed positive area, and accumulates lower endpoints with downward padding. The cheaper alternative uses $-m$ times a bound on $\|d\|$ valid everywhere on the leaf. The tolerance and split heuristics affect only cost and sharpness. No unresolved cells are omitted. Each block emits the exact bit pattern of its accumulated lower endpoint. Python sums the corresponding dyadic rationals exactly and checks the complete tiling.

| Friction | $u$ | Accepted leaves | Strict lower bound on summed integral |
|---|---:|---:|---:|
| [0.20](records/build/upper0.json) | 4.31730 | 4,725,797 | $4.8\cdot10^{-5}$ |
| [0.22](records/build/upper1.json) | 4.18070 | 4,887,680 | $5.0\cdot10^{-5}$ |

Both lower sums are positive. The contradiction in Section 2 gives the upper side over the full weak class. The proof is separate from the explicit residual construction below.

## 4. Elastic algebra for both verifiers

We use the analytic expressions in Walter Lehn's [pinned implementation](https://github.com/xallace/physics-commons-h3d-shakedown/blob/d36b78ed5fb80f49972d19d1587e6fc4062cd519/check.py) with their continuous limits. The upper and lower programs share this change of variables. The exact identities can be checked separately with [check_algebra.py](study/check_algebra.py).

Let $t=M,n=N$ be nonnegative and satisfy $(t+in)^2=(z+i)^2+x^2+y^2$. Equating real and imaginary parts gives

$$
z=tn,\quad x^2+y^2=(1+t^2)(1-n^2),\quad 0\le n\le1.
$$

Put $H=\sqrt{1+t^2}$, $V=1/H$, $U=tV$, $X=xV$, $Y=yV$, $P=\pi/2-\arctan t$, $D_0=HP-U$, $h=tP-1=UD_0-V^2$, $e=1/(1+n)$ and $S=t^2+n^2$. Define
$$
 A=n^3/S,\qquad B=tn^2/S,\qquad C=t^2n/S.
$$
All three extend by zero at $S=0$ because $0\le A,C\le n$ and $0\le B\le\min(t,n/2)$. The normal solution has circumferential stress $T$, radial excess $\Delta$ over $T$, and axial/shear entries
$$
 L=\frac{2}{15} V^2(n+e),\quad T=-L+n(1.3h+0.7V^2),\quad
 \Delta=2L+A-1.4nV^2,\quad
 (\sigma^N_{zz},\sigma^N_{xz},\sigma^N_{yz})=(-A,-BVX,-BVY).
$$

The in-plane block is $TI_2+\Delta\,ww^\top$ with $w$ the direction of $(x,y)$. On the axis $\Delta=0$. To avoid this direction in the Cartesian charts we use $TI_2+Q(X,Y)^\top(X,Y)$ with

$$
 Q= V^2\left(\frac{2}{15}(n+2)e^2-\frac{t^2 n}{S}\right).
$$

Indeed $A-nV^2=-t^2n(1-n^2)V^2/S$ and $(n+e)-3n/2=(1-n^2)(n+2)e^2/2$, so $\Delta=(1-n^2)Q$. In particular the term involving $n/S$ has a factor $t^2$.

For the unit tangential field set

$$
 F_0=-D_0/4,\quad G_0=0.3D_0/16+UV^2(1.7-0.8e^2)/24,\quad
 J_0=BV^3/8-UV^2(3-0.4(n+3)e^3)/24.
$$

In the order $xx,yy,zz,xy,xz,yz$, the entries of $\sigma^T$ are

$$
\begin{aligned}
&X(5.2F_0+12G_0+8X^2J_0),\quad X(1.2F_0+4G_0+8Y^2J_0),\quad -XBV,\\
&Y(2F_0+4G_0+8X^2J_0),\quad n(1.5h+0.5V^2)-X^2CV^2,\quad -XYCV^2.
\end{aligned}
$$

To check the reduction substitute $R=t+in$, $z=tn$ in the original potentials. Then $R+z+i=(1+n)(t+i)$, its log has imaginary part $P$, its reciprocal is $(t-i)eV^2$, and $z/R=tn(t-in)/S$ off the rim. Taking imaginary parts gives $H f_{0,s}=F_0$, $H g_{ss}=G_0$, $H^3g_{sss}=J_0$, $H^2z f_{0,ss}=CV^2/4$, $H z\partial_z f_{0,s}=BV/2$ and $\partial_z f_0=nh$ in the notation of the pinned formulas. The rational terms can be checked by expansion using [simplify.py](study/simplify.py). The given limits supply the rim values. Form $\sigma^N+\mu\sigma^T$ with both signs of $X$. The symmetry of the residual and elastic tensors in $y$ allows $Y\ge0$.

## 5. Primal witnesses and tail

For each row of the chosen JSON take the specified coefficient times the product of
$$
 f(y)=\tfrac12 y^p\left(e^{-\alpha(y-o)^2}+e^{-\alpha(y+o)^2}\right),\qquad
 g(z)=z^q e^{-\beta z}.
$$
Here $o$ is `y0` and $\beta$ is `beta1`. Both `beta2` and `z0` vanish. If the JSON indices are $i,j$, the powers $(p,q)$ are $(2i,j)$ for the longitudinal stress, $(2i,j+2)$ for $\Phi$ and $(2i+1,j+1)$ for $\Psi$. Summing separately gives $\rho_{xx}$ and the potentials with
$$
 (\rho_{yy},\rho_{zz},\rho_{yz})=(\Phi_{zz},\Phi_{yy},-\Phi_{yz}),\qquad
 (\rho_{xy},\rho_{xz})=(\Psi_z,-\Psi_y).
$$
Mixed derivatives commute, hence the three equilibrium equations hold identically. At $z=0$ the factors $z^2$ in $\Phi$ and $z$ in $\Psi$ force each vertical traction to vanish. All components are square integrable by Gaussian and exponential decay. Integration by parts thus proves the exact weak identity. No boundary residual tolerance enters here.

The input checks bound the number of rows by 495, $p\le5$, $q\le4$, $0\le o\le1.2$, $0.55\le\alpha\le48$, $1.4\le\beta\le82$, and the absolute coefficients by $10^5$. For derivatives of orders zero through two, on $y,z\ge0$ use
$$
 |f^{(j)}(y)|\le16000(1+y)^7 e^{-0.55(y-1.2)_+^2},\qquad
 |g^{(j)}(z)|\le8000(1+z)^4 e^{-1.4z}.
$$
For example the second derivative prefactor for $f$ is bounded by $20+4\cdot5\cdot48\cdot1.2+4\cdot48^2\cdot1.2^2+96<16000$ using $|y\pm o|\le1.2(1+y)$. For $g$ the corresponding bound is $12+8\cdot82+82^2<8000$. The two polynomial-exponential envelopes decrease beyond 3 by their logarithmic derivatives, so their global maxima are at most $4^7,4^4$ without the leading constants. For $y\ge16$ or $z\ge64$, use the value at the relevant cutoff and the other global maximum. Each of
$$
 \mathcal D(\rho)=(\rho_{xx}-\rho_{yy},2\rho_{zz}-\rho_{xx}-\rho_{yy},\rho_{xy},\rho_{xz},\rho_{yz})
$$
is therefore bounded in absolute value by
$$
 4\cdot495\cdot10^5\cdot16000\cdot8000\,
 \max\{17^7\,4^4 e^{-0.55(14.8)^2},\ 4^7\,65^4 e^{-89.6}\}<10^{-10}.
$$
The last strict comparison follows, for example, by lower bounding the positive exponentials with their degree-180 Taylor sums. This is the only residual estimate used outside the finite rectangle.

## 6. Enclosing the entire elastic and residual domain

We bound $J_2$ by squaring the five entries of $\mathcal D(\sigma^{el}+\rho)$ with weights $(1/4,1/12,1,1,1)$ and adding. The three boxes below cover all physical points including the unloaded limit. Adjacent boxes may overlap.

* Region 0 uses $(t,b,c)\in[0,2]\times[0,1]^2$. Set $n=\sin(\pi b/2)$, $w_0=\cos(\pi b/2)$, $\theta=\pi c/2$, $X=\pm w_0\cos\theta$, $Y=w_0\sin\theta$, $y=HY$, $z=tn$. This includes the whole contact rim at $t=n=0$. When a denominator $S$ approaches zero, use the bounds on $A,B,C$ from Section 4.
* Region 1 uses $(a,y,z)\in[0,1/2]\times[0,16]\times[0,64]$, with $a=1/t$, $U=(1+a^2)^{-1/2}$, $V=aU$, $n=za$, $Y=yV$, and $|X|=\sqrt{1-n^2-Y^2}$. Discard a box only if a lower bound of $n$ or $Y$ exceeds one, or the upper bound of the radicand is negative. At a mixed box the root enclosure covers its physically allowed subset. At $a=0$ this gives the unloaded state at every finite $(y,z)$ in the rectangle.
* Region 2 uses $(a,b,c)\in[0,1/2]\times[0,1]^2$ with the same angles as region 0 and the same $U,V$ as region 1. This whole angular range is tested against the small residual enclosure of Section 5. We use this conclusion **only** where $y\ge16$ or $z\ge64$, including the unloaded limit there. All finite points outside the rectangle have $t\ge2$, since $z\le t$ and $y\le H$.

In regions 1 and 2 put $I=1/(1+(na)^2)=t^2/S$. Then $A=n(na)^2 I$, $B=n^2a I$, $C=nI$ and $D_0=\sqrt{1+a^2}(\arctan a)/a-U$, with the quotient equal to 1 at zero. The alternating series through $a^{40}/41$ has error at most $2^{-42}/43<10^{-14}$.

The second coordinate is first partitioned into 16 equal strips. Within each strip the recursion bisects exactly one coordinate at a time. Every split has dyadic centers and radii. The split cutoff $10^{-10}$ and initial extent at most 64 ensure fewer than 42 significant bits for all endpoints and midpoints. Children cover their parent with disjoint interiors. Every leaf is either provably outside region 1's physical subset or has an outward bound strictly below a downward bound on $1/c^2$ for both signs of $x$. Each strip independently requires an exact integer sum of $2^{d_{\max}-d}$ over accepted leaves of depth $d$ equal to $2^{d_{\max}}$. The root has depth 0 and $d_{\max}\le62$. Depth failure, small unresolved boxes or failed arithmetic checks cannot count as a pass. Neither coordinate priority nor the order of the searches is used in the proof.

## 7. Residual Taylor enclosures

The source files `table.h` and `cover.cpp` are the executable part of the lower proof. Coefficients in `case020.inc` and `case022.inc` are generated by `inputs.py`. The overlapping tiles use centers $b=x+h/2$ for a step $h$ beginning at $x$. The initial steps for $y,z$ are $1/16,1/128$. They double at $2,4,8$ and at $1/8,1/4,\ldots,32$ respectively. There are 80 by 88 tiles. A tile is used only after proving that each entire normalized argument lies in $[-1,1]$. An uncertain choice triggers subdivision.

For one term put $\xi=b+hv$, $f(\xi)=\xi^p\exp(-\alpha(\xi-o)^2-\beta\xi)$. Only one of $\alpha,\beta$ is nonzero on each axis. The exponent is $A+Bv+Cv^2$ with
$$
 A=-\alpha(b-o)^2-\beta b,\quad B=-h(2\alpha(b-o)+\beta),\quad C=-\alpha h^2.
$$
Expansion of the exponential has coefficients $s_0=\exp A$, $s_1=B s_0$, $s_i=(B s_{i-1}+2C s_{i-2})/i$ by differentiation. Convolution with the binomial expansion of $(b+hv)^p$ gives the coefficients $a_i$ of $f$. The order-$j$ physical derivative has coefficient $a_{i+j}(i+j)!/(i!\,h^j)$, $0\le j\le2$. The reflected terms have weight $1/2$ unless $o=0$, where one suffices.

On $|v|=4$ a modulus bound is
$$
 M=(b+4h)^p\exp(A+4|B|+16|C|).
$$
By Cauchy's integral formula $|a_i|\le M4^{-i}$. For degree $K=30$ the remaining derivative series on $|v|\le1$ is bounded by
$$
 M h^{-j}\sum_{r\ge K+1+j} r^j 4^{-r}
 \ \le\ 2 M h^{-j}(K+3)^j4^{-K-1-j}.
$$
Indeed the ratio in the series is below $1/2$. If the exponent in the circle bound is very negative the code may omit the series entirely, enclosing it by $2M/\min(1,h)^2$ by the Cauchy derivative estimate on a disk of radius one about each $|v|\le1$. The test for using this alternative affects efficiency only.

For a univariate series denote the sum of absolute upper bounds from index $i$ onwards by $R_i$, including the analytic remainder. With total degree $L=14$ the absolute error from truncating a product is bounded by
$$
 R_{L+1}(f)R_0(g)+\sum_{i=0}^L |f_i|R_{L+1-i}(g).
$$
The implemented convolution multiplies by the mode coefficient with ball arithmetic, sums the derivative products, and combines the six stresses into the five unscaled entries of $\mathcal D$. Each stored polynomial $P$ has an absolute error budget containing the sum of all omitted tails, the 120 coefficient radii, and an evaluation allowance. Absolute sums of the nominal coefficients weighted by $i(i-1),ij,j(j-1)$ bound $|P_{11}|,|P_{12}|,|P_{22}|$ on the square. We use derivatives only of this nominal polynomial. Its uniform **value** error is added afterwards.

For normalized inputs with centers $a,b$, total radii $r,t$ and nonlinear errors $e_a,e_b$ as in Section 8, Horner evaluation supplies $P(a,b),g=P_1(a,b),h=P_2(a,b)$. The new linear part is the linear combination with coefficients $g,h$. To the polynomial budget add
$$
 |g|e_a+|h|e_b+\tfrac12 H_{11}r^2+H_{12}rt+\tfrac12 H_{22}t^2.
$$
This encloses the Taylor remainder along the line segment inside the square. In particular no assumption about smoothness of the error as a function of the tile coordinates is needed.

## 8. Arithmetic contract and allowances

Both proofs assume correctly rounded binary64 addition, subtraction, multiplication, division and square root in round-to-nearest mode with gradual underflow, ordinary round-to-nearest conversion of literals, no reassociation, extended precision or fused contraction, and no overflow. Use the documented build flags. The source rejects fast math and checks the binary format. The input bounds, finite radii, checked divisions and subdivision keep all working magnitudes far below overflow. As with other machine-assisted enclosures this contract and the implementation are part of what a reviewer should check. No ordinary library trigonometric or exponential evaluation is trusted in any enclosure. The upper search can call numerical functions to propose positions, but the position and weight choices are subsequently treated as constants and checked by the enclosing evaluation.

Let $u=2^{-53}$. A rounded elementary result has relative error at most $u$ in the normal range, with an additional absolute allowance $2^{-1074}$ valid down through subnormals. For $k$ consecutive operations on a product or a sum of nonnegative terms the relative bound $\gamma_k=ku/(1-ku)$ follows by expanding the product of the rounding factors. For signed sums apply it to the sum of absolute contributions. We detail the slack used in the code.

1. `up` and `dn` displace by $10^{-14}$ times the absolute value plus $10^{-230}$, covering the final rounding and short scalar bound expressions (fewer than 20 operations, $\gamma_{20}<2.3\cdot10^{-15}$). `inflate` on a nonnegative error multiplies by $1+10^{-12}$ and adds $10^{-220}$. The longer unsigned sums within a single such update use at most 120 coefficient terms and fewer than 500 operations along any path. Accumulated tails are inflated after each product. These additive cushions also cover underflow in the short updates. The extraction step checks the binary encoding error against $10^{-15}$ relative to each original decimal. The input balls allow $3\cdot10^{-15}$ relative, and non-dyadic constants in the affine evaluator use `rat` with $10^{-15}$ relative allowance.
2. A `Ball` represents $c\pm e$. Addition sums the radii, multiplication uses $(|c|+e)e'+e|c'|$, and division by an exact positive integer divides the radius. Each adds $10^{-15}$ times the absolute rounded center before `up`. For the exponential, an upper argument below $-120$ permits $0\pm10^{-51}$. Otherwise $|x|\le128$ is checked. At $x/256$ the degree-16 Taylor error is bounded by $\exp(1/2)2^{-17}/17!<10^{-19}$. Add this radius and square the ball eight times.
3. Each `J` represents $c+\ell\cdot\eta+\varepsilon$ for the same three box variables $|\eta_i|\le1$ and an arbitrary $|\varepsilon|\le e$. Write $r=\|\ell\|_1+e$ with outward rounding. Products keep $cc'$ and $c\ell'+c'\ell$ and add $|c|e'+|c'|e+rr'$ to the error. A dot component takes two rounded products and one sum. Summing their absolute input magnitudes and the center contribution costs at most $(|c|+r)(|c'|+r')$. The $3\cdot10^{-15}$ multiple of this product dominates $\gamma_3$ times that quantity. The $2\cdot10^{-15}$ multiples used for addition, scalar scaling and slope propagation likewise dominate the corresponding one-step errors. Every error combination ends with `inflate`.
4. Smooth unary functions keep the derivative at the center times the affine part and add the absolute slope times the input error. The reciprocal at $m>r$ has quadratic remainder at most $r^2/(m^2(m-r))$ by exact division. The code rounds $m-r$ downward and pads the value and slope by $4\cdot10^{-15}/m$ and $5\cdot10^{-15}/m^2$ respectively. For a positive lower endpoint $l$ of the root input the quadratic term is at most $r^2/(8l\sqrt l)$. The Taylor branch requires $l\ge0.1m$ and hence $r\le m$ so $6\cdot10^{-15}\sqrt m$ covers value and slope rounding. Otherwise the root range uses zero and the upward square root of the nonnegative upper endpoint.
5. At a dyadic angular center in $[0,1]$, Taylor polynomials for $\sin,\cos$ at the scaled argument have degrees 23 and 22. Their analytic remainders are at most $(\pi/2)^{24}/24!<9\cdot10^{-20}$ by the alternating series. For roundoff, the absolute sums are at most $\sinh(\pi/2)$ and $\cosh(\pi/2)$, each below 2.51. Per monomial there are at most 11 Horner layers (three operations each), 11 repeated roundings of the squared argument, 23 uses each of the rounded angle constant and the argument multiplication, and two final products. Thus $\gamma_{92}\cdot2.51(1+\pi/2)<7\cdot10^{-14}$ covers value and slope with input radius at most one. The code pads by $10^{-13}$ plus $1.24r^2$ since $\pi^2/8<1.24$.
6. For $t\in[0,2]$ evaluate $P$ at the center $m$ as $\pi/2-\arctan m$ when $m\le1/2$ and $\pi/4-\arctan((m-1)/(m+1))$ otherwise. The reduced argument has magnitude at most $1/2$. The alternating polynomial through degree 49 errs by at most $2^{-51}/51$. Its absolute series sums to less than 0.55. Allowing four operations per layer, division of the odd coefficients and the final product gives $\gamma_{104}\cdot0.55$ plus the input error (below $4u$ by subtraction and division, propagated with derivative at most one for arctangent). Including the angle constant and subtraction gives an absolute error below $8\cdot10^{-15}$ for $P$. Direct differentiation gives
$$
 D_0'=tVP-V-V^3,\qquad D_0''=V^3P+3tV^5.
$$
Here $H\le\sqrt5$, $tV\le1$ and $|D_0''|<5$. The error in $P$ contributes less than $2.6\cdot10^{-14}$ to value plus slope times $r\le1$. The remaining algebra uses products of $H,V$ with at most 20 rounded factors per term, with sum of absolute term magnitudes below 9. The $10^{-13}+2.5r^2$ allowance covers both numerical and analytic errors.
7. For the nested Horner evaluation in Section 7, let $N$ be the absolute coefficient sum. Since both arguments have magnitude at most one, value contributions sum absolutely to at most $N$ and the two gradient contributions together to at most $14N$. The linear propagation and absolute gradient terms use normalized input radii at most one. Even allowing 2,000 rounded operations along each path (the two degree-14 Horner loops use fewer than 200 along a path), the combined error is bounded by $\gamma_{2000}(1+2\cdot14)N<10^{-11}N$, as included in `p.err`. The Hessian bounds and residual error totals are separately inflated.

The resulting certified inequalities in every strip imply $m(\rho)\le1/c$ for the specified fields. Taking the supremum proves the lower side. This step uses positive-width enclosures on a compactified covering and the analytic tail, independently of any numerical grid score.

For the upper integration, the same bounds for affine operations and composition apply with two active box variables. The two rational endpoints $m=100000/G$, with $G=431730,418070$, are covered by `literal` since the operations computing $1/(G/100000)$ have error below $3\cdot10^{-15}$ relative. The same allowance covers the rounded input polynomials and the constants $\mu,\sqrt3,1/(2\sqrt3)$ and the rational coefficients of the elastic field. The Taylor branch for $D_0$ in (2) requires a center in $[0,2]$ and radius at most 1. It is sufficient that the exact argument be nonnegative, since the segment joining it to the center then has the same second derivative bound. The code requires positive lower bounds on divisors, bounds $Q$ away from zero, and uses a nonnegative square root enclosure even for a mixed interval. It charges the unloaded estimate when a direct enclosure is unnecessary or unusable. The third normalized linear coefficient is zero in this two-dimensional integration.

When using the fallback, `mag5` takes a padded square root of the sum of five squared component magnitude bounds. The factor $1+10^{-12}$ covers the fewer than 20 unsigned operations there. The product with the upper bound on $m$ is rounded outward. A chosen signed lower bound is multiplied by a ball for the cell area and each update of the signed partial sum uses `dn`, so an uncertain sign of a contribution does not affect inclusion. The acceptance decision uses the lower sums only. Floating center sums, error summaries and optimizer estimates are diagnostics.

## 9. Verification records and limits

The final witnesses are [mu020](submission/mu020.json) and [mu022](submission/mu022.json). The lower verifier reads goal integers 43044 and 41682, testing against a downward enclosure of $10^8/\mathrm{goal}^2$. The integer square is exact in signed 32-bit range. In the recorded optimized build we obtain the following leaf counts. A leaf may include positions ruled out geometrically in region 1. The count alone carries no mathematical weight. The verifier rebuilds the entire tree, including every inequality.

| $\mu$ | Region 0 | Region 1 | Region 2 | Total | Maximum depth |
|---|---:|---:|---:|---:|---:|
| [0.20](records/build/lower0.json) | 4,624,455 | 129,546 | 156 | 4,754,157 | 55 |
| [0.22](records/build/lower1.json) | 12,860,560 | 108,315 | 155 | 12,969,030 | 56 |

Run [verify_all.py](verify_all.py) as described in [README](README.md). The script reconstructs the lower inputs and executable in a fresh temporary directory. It uses only the four frozen JSON witnesses and source files. Recorded scores and logs are never inputs. The [fresh build log](records/replay.log) supplies the second replay. The 495-mode source code for the lower enclosures is [here](tight/cover.cpp) with the [polynomial code](tight/table.h), [input conversion](tight/inputs.py) and [batch driver](tight/batch.py).

The optional [algebraic checks](study/check_algebra.py) and [diagnostic probes](diagnostics.py) test the reduction and compare the two verifiers against the pinned original Cartesian field. The latter also compare the exactly expanded velocity polynomials with evaluation of the splines and their derivatives by SciPy. None of the finite sampling checks is used to prove a continuum inequality. Both compilation settings use the same mathematical argument. This is a computer-assisted proof for review, without a proof-assistant formalization.

The upper verifier needs only the two weak test fields. The lower verifier needs only the two residual fields. The tolerances in the numerical grid checker play no part on either side. The upper and lower inequalities are over the specified weak class. They do not imply an exact supremum or a unique critical mechanism.

## Attribution

Walter Lehn supplied the [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/609), the [elastic formulas and checker](https://github.com/xallace/physics-commons-h3d-shakedown/tree/d36b78ed5fb80f49972d19d1587e6fc4062cd519) and the starting 243-mode records. [李文韬's submission #735](https://github.com/OpenRSI-Foundation/physics-commons/issues/735) reports 4.361 and 4.219 using a sliding cap and a local variance argument. It is relevant prior work for testing the weak equilibrium identity and eliminating the residual. Our final obstruction uses a two-dimensional polynomial velocity field with a transverse stream function, all three rows of the weak identity and a pointwise weighted square completion. The initial cap experiments appear in the [log](log.md). OpenAI Codex (GPT-6) assisted with the calculations, software, derivations and drafting.
