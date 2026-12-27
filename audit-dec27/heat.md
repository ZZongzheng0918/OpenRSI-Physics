# Independent heat and projection checks for PC-90962

This supplement concerns [issue 9471](https://github.com/OpenRSI-Foundation/physics-commons/issues/9471) at [commit 238ed994](https://github.com/ZZongzheng0918/pc-90962-oscillatory-flow/tree/238ed994b23a60993e959be163ce2926d416cbeb/submission). All note and equation references below are to that version. For an open bounded convex section of area $\pi$, put
$$
 r=P/(2\pi),\quad d=r-1,\quad k=\sqrt\omega,\quad x=k/r,\quad
 F=i\omega Q_\Omega/\pi,\quad B(k)=|i\omega Q_B/\pi|.
$$
The strict inequalities below concern nondisks. We use the conformal comparison through $29/4$ to reach $r\ge1.06$, and the separate comparison through $\omega=14$ only in the last step.

## 1. A second verifier

Run the following with Python 3.12 and python-flint 0.9.0. The last argument is the original submission directory. The companion uses 128-bit Arb arithmetic and no submitted code. It checks the SHA256 hashes of the three original JSON files, including line endings.

~~~sh
python -I -B heat_check.py path/to/submission
~~~

The inputs are the integer coefficients of the spectral inequalities. We discard the original frequency ranges of every row, retain only its central angle and reconstruct all frequency and angle covers. The procedure uses different variables for the spectral interpolation, different disk and angle enclosures, and a second exit-time quadrature.

### Continuous spectra

Write $y=\lambda/\omega$ for a Dirichlet eigenvalue. With the probability weights of §9 of `global.md`,
$$
 F=\mathbb E (1-iy)^{-1},\qquad \mathbb E(1/y)\le x^2/6 .
$$
A row with central angle $\phi$ and nonnegative coefficients gives the proposed majorant
$$
 R(y)=c+a/y+\sum_j w_j f_j(p_j^2y)-\operatorname{Re}(e^{-i\phi}/(1-iy)).
$$
The functions $f_j$ in order are $L,J,G_0,G_1$ of (E1) in `heat_extra.md`. To prove $R>0$, work in $t=\log y$. The absolute second derivative of the complex resolvent in this variable is $y/(1+y^2)\le1/2$. For $u=p_j^2 y$, the four second derivatives of the kernels are $e^{-u}$ times
$$
 u^2-u,\qquad (u-11u^2+11u^3-2u^4)/2,\qquad
 u^3-2u^2,\qquad -10u^2+11u^3-2u^4.
$$
Bounding each monomial with $(j/e)^j$ gives absolute bounds $C=(1,16,3,30)$. On a cell $l\le y\le h$, the required endpoint surplus is therefore
$$
 \frac{\log^2(h/l)}8\left(\frac12+\frac a l+\sum_j w_j C_{f_j}\right).
$$
The verifier starts at $[2^{-24},2^{24}]$ and splits at geometric means until both endpoints exceed this allowance. The chord error bound then proves strict positivity on the entire cell. Below the first endpoint $J\ge0$, and each other kernel is at least $1-u$ since $p_j\le4$. The projection is at most $\cos\phi+2^{-24}\sin\phi$. Above the last endpoint $p_j\ge0.1$ gives $u>200$ and each possibly negative kernel is at least $-2u^2e^{-u}>-10^{-70}$. The projection is at most $2^{-24}$ there.

### Frequency and angle coverage

For each cell $l\le x\le h$, substitute (20), (23) or (E1) as applicable. The constant, linear and quadratic powers of $1/x$ and the $ax^2/6$ term together form a convex function of $1/x$. Take the greater of its two endpoint upper bounds. In (23) lower bound the subtracted factor $z^2\eta(z)$ by $(p/h)^2\eta(p/l)$, since $\eta$ is nonincreasing. In (E1) evaluate the increasing $T,U$ terms at $z=p/l$ and lower bound $(z/r)^2$ by $(p/(h r_{\max}))^2$. The result $U_i$ bounds $\operatorname{Re}(e^{-i\phi_i} F)$ throughout the cell.

Use the positive series of §10 in `global.md` through index 80 for a lower bound $B_*$ on the disk amplitude at the smallest admissible $k$. The ratio increases with $k$ by positive covariance and common truncation lowers it. Write $b_i=\tan(\phi_i/2)$ and $b=\tan(\arg F/2)\in[0,1]$. The identity
$$
 \cos(\arg F-\phi_i)=1-\frac{2(b-b_i)^2}{(1+b^2)(1+b_i^2)}
 \ge 1-\frac{2(b-b_i)^2}{1+b_i^2}
$$
gives a closed interval around $b_i$. The code selects an integer radius $j$ in units $2^{-32}$ and directly rechecks
$$
 B_*\left(1-\frac{2(j\,2^{-32})^2}{1+b_i^2}\right)>U_i .
$$
If $|F|\ge B_*$, that direction is impossible everywhere on the interval. Sorting the intervals and testing adjacent endpoints certifies coverage of the real interval $[0,1]$. Otherwise bisect the frequency cell. Every accepted cell includes both endpoints.

## 2. Analytic steps behind the projections

Here are details of the passages at nonsmooth boundaries and extinction. Use a Brownian hull $K$ with generator $\Delta$ and $D_s=\overline\Omega\ominus sK$. For each fixed path, $g(s)=|D_s|/\pi$ is zero at and after extinction $\tau$. Indeed a surviving interior ball would leave enough slack for a further increase of $s$ since $K$ is bounded. Before extinction, §9 gives $g'(s)=-2V(D_s,K)/\pi$. One justification of the limit from enclosing polygons is to integrate this derivative on $[0,b]$ for $b<\tau$. The intersections of the polygon erosions decrease to $D_s$ and converge in Hausdorff distance by compactness. The support integrals against the fixed measure $dS_K$ converge by domination. Continuity of the limiting integral follows from concavity of $V(D_s,K)$ on $(0,\tau)$ and the inclusion of a homothetic copy of $D_0$ of ratio tending to one as $s\downarrow0$. This gives the claimed derivative, including the right derivative at zero.

The concavity used here follows from Minkowski interpolation of $D_s$ and the positive support integral against $dS_K$. Consequently $g'$ is convex, so its derivative $q$ is nondecreasing up to extinction. The inclusion $D_s\supset D_{s+h}+hK$ gives $q\ge2|K|/\pi$ almost everywhere. The derivative $g'$ is absolutely continuous on compact interior subintervals. Its continuity at zero and monotonicity permit passage to the initial endpoint in the integral formula. Put $M=V(D_0,K)/\pi$. Then
$$
 g(s)-sg'(s)/2 \le 1-Ms,\qquad
 g(s)-s^2g''(s)/2\le 1-2Ms
 \quad(0<s<\tau)
$$
almost everywhere. Indeed the remainder in the first is $\int_0^s(s/2-v)q(v)\,dv\le0$ by pairing $v,s-v$. For the second, use $q(v)\le q(s)$ in $\int_0^s(s-v)q(v)\,dv$. Replacing the right sides by their positive parts extends the inequalities to distributions on the positive axis. At $\tau$ the function is continuous and the only extra term in $g''$ is a nonnegative atom, possibly zero. In particular this atom has the favorable sign in both the $J$ and $G_1$ estimates. The test-function argument is integrable under path expectation, since $0\le g\le1$, $|g'|\le2M$, and $g''$ has total mass at most $2M$.

For the $J$ improvement, writing $a=|K|/\pi$ gives $a\tau^2\le 2M\tau-1$. On $\tau\le s$, maximize $2Ms\,v-v^2$ for $v\ge1$ to obtain
$$
 s^2a\le (2Ms-1)_++(Ms-1)_+^2 .
$$
The mean $\mathbf E a=1$ follows by the support area formula in §12 of `curvature.md`. For each fixed direction the perpendicular coordinate at the unique maximizing time has conditional second moment twice that time. The maximizing time has mean $1/2$ by time reversal. The squared maximum in the original direction has mean two. Fubini applies since both quantities are bounded by the squared path supremum, which has finite expectation. This proves the mean without assuming smoothness of the random hull. Averaging the extinction loss with the centered support distribution in §3 of `heat_extra.md` proves (E1). Its bounds are pointwise because both the heat transform and the final majorants are continuous for positive scale.

For (18), the second moment of $M$ uses the endpoint chord of the directional covariance. For a finite mesh, use the smooth maximum of linear functions in §9 of `global.md`. Its second correlation derivative is the expectation of $\operatorname{tr}(AB)$ for two positive semidefinite Hessians $A,B$. This is nonnegative because it equals $\operatorname{tr}(A^{1/2}BA^{1/2})$. The chord bound passes through the limit by square integrability of the path supremum. The linear part vanishes upon averaging the centered normal measure. For (23), the variance bound follows by integrating the completed square in §12 only over the paths with $\tau\le s$. Dividing by the positive $1-4rs/\sqrt\pi$ is needed only where $\eta>0$.

## 3. An independent exit bound

Assume $r<1.06$ and $kd\ge5/4$. Then $k\ge125/6$. Write $h$ for wall distance, $\rho$ for inradius, $d\mu=-\Delta h$, $L=x/\sqrt2$, $T=k\rho/\sqrt2$ and $t=kh/\sqrt2$. The survival function of $t$ under $\mu/P$ is the rescaled inner perimeter divided by $P$, by §7 of `proof.md`. Its integral is $L/2$ by coarea. It is concave before $T$ and may jump at $T$. The bound on inner perimeter $P(y)\le P-2\pi y$ yields $T/L=r\rho>0.74$, hence $T>10$. From §11 and (T1) of `tail.md`,
$$
 0\le\phi=\arg F<0.09,\quad
 |F|\le |1-2r/z|+(2/x)\mathbb E_{\mu/P}f,\quad
 f=e^{-t}\operatorname{Re}(e^{-i(\pi/4+t+\phi)}v),
$$
where $z=k e^{i\pi/4}$ and $v=1-i\omega u$. The estimate of §11 uses the comparison of the survival function of $h$ to $(1-ry)_+$. Before extinction their difference is concave and starts at zero, so it can change sign only from positive to negative. After extinction it is nonpositive. Its integral is zero, so its integral against a decreasing exponential is nonnegative.

For the pointwise bound, $v$ equals the average of $e^{-i\omega\tau_\Omega}$ for exit time $\tau_\Omega$, by stopping in the interior then passing to exit using boundedness and boundary continuity. Hitting a supporting line at distance $h$ takes at least as long. Its scaled hitting time $Y$ satisfies $\mathbf P(Y\ge b)=\operatorname{erf}(t/\sqrt{2b})$. On each cell $[l,h_1]$ of length $1/700$ up to $1.8$, put $u=\pi/4+l$, $c=\pi/4+h_1+0.09$. For $0\le y\le u$, exceeding $\cos y$ requires $Y\ge2\pi-c-y>0$. Sum the increments of $\cos y$ in reverse order with 91 equal subdivisions on $[0,u]$, using the larger endpoint probability for each increment, exactly as in the layer estimate of `tail.md`. Independently, the circular mean identity at distance $h$ and three positive terms in $|I_0(zh)|^2$ give
$$
 |v|\le (1+t^4/8+t^8/1536)^{-1/2}.
$$
Use the smaller upper bound for the cosine average on each cell, and only the circular bound after $1.8$. Integrate $e^{-t}$ exactly on every cell, freezing the circular bound at $6$ thereafter. The resulting nonnegative envelope $g\le e^{-t}$ satisfies
$$
 \int_a^T g(t)\,dt\le0.462(1-a/T)^2,\qquad 0\le a\le T-1.
$$
For $a\le1$ sum from the left endpoint to infinity and use the right endpoint and $T=10$ on the right side. For $1\le a\le T-1$, the ratio $e^{-a}/(1-a/T)^2$ is log convex, so its endpoint values suffice.

The increasing density $p$ of the law of $t$ before $T$ is a mixture of uniform densities on $[a,T]$. Use mass $Tp(0+)$ at zero and $(T-a)\,dp(a)$ on $(0,T)$ for the mixing law. Include the atom at $T$ as a degenerate interval. Fubini recovers the full law, including total mass, and $\mathbf E(a+T)=L$. Thus
$$
 L\mathbb E f\le 0.462L(2T-L)/T^2+Le^{1-T}<0.464 .
$$
The Riccati error for the disk is below $0.03$ by §4 of `tail.md`. For the three integral terms there, bound $s^{-3/2}$ at the left endpoint of each of $[1,k/2]$, $[k/2,4k/5]$, $[4k/5,k]$, then integrate the exponential. The verifier checks the decreasing upper bound at $125/6$. Hence the two bounds
$$
 |F|\le1-\sqrt2/x+(1.078+2\sqrt2\cdot0.464)/x^2,\qquad
 B(k)\ge1-\sqrt2/k+0.94/k^2
$$
are strictly ordered since $1.06^2(1.078+2\sqrt2\cdot0.464)-0.94<5\sqrt2/4$.

## 4. Coverage and run record

The 85, 61 and 80 rows of `stronger.json`, `curvature.json` and `heat_extra.json` passed on 168701, 117431 and 250983 closed log-spectral cells respectively plus both tails. The following are the new counts of accepted $x$ cells, each covering every phase.

| Bound | $x$ interval | Minimum $k$ used | Cells |
|---|---|---|---:|
| (20) | $[1,36]$ | $\min(1.17x,x+2)$ | 192 |
| (23) | $[2.25,17]$ | $1.12x$ | 132 |
| (E1), $1.06\le r\le1.07$ | $[2.4,40]$ | $1.06x$ | 164 |
| (E1), $1.07\le r\le1.12$ | $[2.4,40]$ | $1.07x$ | 124 |
| (E1), $r\le1.06$ | $[3.5,7]$ | $\min(1.055x,x+0.27)$ | 196 |
| Same | $[7,10]$ | $\min(1.030x,x+0.27)$ | 137 |
| Same | $[10,24]$ | $\min(1.020x,x+0.27)$ | 394 |
| Same | $[24,34]$ | $1.020x$ | 156 |
| Same | $[34,41]$ | $1.030x$ | 32 |

The exit check passed on 4200 cells with 91 levels where needed. The counts above apply to the independent verifier. They differ from the original partition counts.

**Order of implication.** The first row and §11 of `global.md` prove the preliminary alternatives $r\ge1.17$ or $kd\ge2.45$. For $x\le1$ either forces $r\ge1.17$ and the two-term disk comparison applies. For $x\ge36$ the bound $3.88r^2-0.94<\sqrt2 kd$ follows for $r\le1.064$ from $kd\ge2.45$, and for $r\ge1.064$ from $kd\ge36r(r-1)$. The second row then covers $1.12\le r\le1.17$ with the left tail handled by $(2.25\cdot1.17)^2<29/4$ and the right tail by $1.12x\ge x+2$ for $x\ge17$ through $36$ and §11 above $36$. Rows three and four give $r\ge1.06$ since $(2.4\cdot1.12)^2<29/4$ and $40\cdot1.06\cdot0.06>2.45$. The exit bound now yields $kd\ge1.25$ without any perimeter restriction.

Finally take $r<1.06$, $\omega>14$, so $x>3.5$. The last five rows prove the $r\ge1.055$ test through $x=41$. For $x>41$ even $r\ge1.030$ gives $kd>1.25$. With $r<1.055$ and $\omega\ge55$ one has $x>7$, so the $r\ge1.030$ test follows. With $r<1.030$ and $107\le\omega\le1156$ one has $10<x\le34$, giving the $r\ge1.020$ test. For $\omega\le576$ and $r<1.055$, $kd\ge0.285$ implies $x\le24$ and $k-x=kd/r>0.27$. These implications include all claimed endpoints. No further frequency region is claimed here.
