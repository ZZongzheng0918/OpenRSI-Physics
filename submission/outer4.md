# Real shifts, heat projections and phase control at a possible contact

Zongzheng Zhang, Tsinghua University  
Research supplement for [PC-90962](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605)

For a bounded open convex planar section of area $\pi$ let $Q$ denote the integral of the weak zero-trace solution of $(-\Delta+i\omega)u=1$, and $Q_B$ the corresponding value for the unit disk. Write
$$
 k=\sqrt\omega,\quad q=1/k,\quad r=P/(2\pi)=1+d,\quad t=rq,\quad
 F=i\omega Q/\pi,\qquad B(k)=|F_B(k)|.
$$

**Theorem.** If $\Omega$ is a nondisk and $|Q|\ge |Q_B|$, then $26<\omega<484$. In each closed band below, $k^2d<D$ is necessary. At a shared endpoint use either bound.

| $k$ | $D$ | $k$ | $D$ |
|---|---:|---|---:|
| $[5.09,5.14]$ | 0.90 | $[5.14,5.30]$ | 0.87 |
| $[5.30,5.40]$ | 0.84 | $[5.40,5.50]$ | 0.81 |
| $[5.50,5.65]$ | 0.78 | $[5.65,5.85]$ | 0.75 |
| $[5.85,5.925]$ | 0.72 | $[5.925,6.05]$ | 0.69 |
| $[6.05,6.60]$ | 0.66 | $[6.60,9.40]$ | 0.68 |
| $[9.40,10]$ | 0.71 | $[10,12]$ | 0.68 |
| $[12,16]$ | 0.57 | $[16,21]$ | 0.51 |
| $[21,25.5]$ | 0.465 | $[25.5,33.5]$ | 0.575 |

A further necessary condition is
$$
 -1.38 < v := \frac{\operatorname{Im} F-\sqrt2\,t}{t^2} < -0.70 .
 \tag{S1}
$$
At equality of the moduli this implies $|\arg F-\arg F_B|<0.034$ radians. The arguments lie in the first quadrant. No boundary smoothness is required.

## 1. Two-sided real tests

Use the spectral probability of [the two-time heat estimate](outer3.md). Each real normalized Dirichlet eigenfunction $\varphi$ with eigenvalue $\lambda$ carries weight $(\int\varphi)^2/\pi$. With $y=q^2\lambda$,
$$
 F=\mathbb E\frac{1+iy}{1+y^2},\qquad
 R_s=\mathbb E\frac{s}{s+y}\quad(s>0).
$$
The real number $R_s$ is the supremum of
$$
 \pi^{-1}\int_\Omega(2f-f^2-q^2|\nabla f|^2/s)
$$
over real $H^1_0$ functions. Nonnegative functions suffice by taking the positive part. Schwarz rearrangement preserves both integrals of $f$ and $f^2$ and decreases the gradient cost by Pólya–Szegő. Hence
$$
 R_s\le R_{s,B}(q)=1-\frac{2I_1(\sqrt s/q)}{(\sqrt s/q)\,I_0(\sqrt s/q)} .
 \tag{S2}
$$
The expression on the right follows by solving the radial equation. It is convex as a function of $q^2$ by its positive spectral expansion.

For the complementary inequality put $\xi(x)=|\{z\in\Omega:\operatorname{dist}(z,\partial\Omega)>\operatorname{dist}(x,\partial\Omega)\}|/\pi$. This variable is uniform on $[0,1]$ under normalized area. The inner-parallel argument of [the real-shift note](contact.md), §1, gives for smooth $g$ with $g(1)=0$
$$
 \pi^{-1}\int_\Omega|\nabla g(\xi)|^2\le
        4\int_0^1 (\xi+r^2-1)g'(\xi)^2\,d\xi .
$$
Fix an arbitrary $k_0>0$, $w=k_0\sqrt s$, $m=I_1(w)/I_0(w)$ and use
$$
 g(\xi)=1-\frac{I_0(w\sqrt{\xi})}{I_0(w)},\quad
 H=1-2m/w,\quad A=m^2-H,\quad C=1-m^2-I_0(w)^{-2}.
$$
The trial is smooth at zero by the even power series. Then
$$
 R_s\ge m^2-k_0^2[(A-C)q^2+Ct^2].
 \tag{S3}
$$
Indeed the normalized gradient cost on the unit disk at $q_0=1/k_0$ is $4\int \xi g'^2/w^2=A$ and the trial value is $H$. The cost identity follows by differentiating (S2)'s disk response in $q^2$ at $q_0^2$ and multiplying by $-q_0^2$. The derivative keeps the trial fixed because the first variation in the trial vanishes. The maximizer is a differentiable family by its explicit formula, and $m'=1-m^2-m/w$. The additional cost is given by
$$
 \frac4{w^2}\int_0^1 g'^2\,d\xi
  =\frac2{I_0(w)^2}\int_0^w\frac{I_1(x)^2}{x}\,dx=C,
$$
since $(I_0^2-I_1^2)'=2I_1^2/x$. Substitution at the actual $q$ and $(r^2-1)q^2=t^2-q^2$ prove (S3). The same scalar spectral inequality works over many frequencies while $k_0$ may be chosen afresh on every parameter cell.

## 2. A convex bound for the disk

Use a tangent lower bound for $B^2$. For independent disk eigenvalues $\lambda,\gamma$ sampled with the spectral weights,
$$
 B^2=\mathbb E\frac{2\lambda}{(\lambda+\gamma)(1+\lambda^2 q^4)}.
$$
This follows by symmetrizing the product of the two complex resolvents, as in [the coupling proof](coupling.md) §2. It gives convexity in $q^4$. On the positive axis the series in [§10 of the global proof](global.md) gives
$$
 B(k_0)^2=\mathbb E_* b_j,\qquad
 b_j=j/(j+1),\qquad
 w_j=\frac{(k_0^4/16)^j}{(j!)^2(2j)!}.
$$
Here the expectation uses weights $w_j/\sum w_j$. Thus, with
$V_*=\mathbb E_*j-\mathbb E_*b_j-(\mathbb E_*j)(\mathbb E_*b_j)$,
$$
 B(k)^2\ge\mathbb E_* b_j+V_*-V_* k_0^4 q^4 . \tag{S4}
$$
In fact $V_*=\operatorname{Cov}_*(j,b_j)$ since $jb_j=j-b_j$. It is the derivative of the ratio with respect to $\log(k_0^4)$.

## 3. Verification for every spectral argument

The [integer and rational verifier](verify_outer4.py) uses
$$
 \frac{1+\alpha y}{1+y^2}\le c+\sum w_i f_i(y),\qquad
      -1\le\alpha\le0.99,\quad w_i>0 .
 \tag{S5}
$$
The real-shift kernels $-s/(s+y)$ and $s/(s+y)$ have codes 6 and 7 respectively. The other six kernels and their bounds are exactly (OT3)–(OT4) and §§2–4 of [the two-time heat proof](outer3.md). In particular the two-time estimates use monotonicity of the second derivative of an erosion area up to extinction and a tail allowance after extinction.

All data are integers. A band $[a,b,D,\text{rows}]$ uses thousandths for the $k$ endpoints and the threshold on $k^2d$. Each row gives the $v$ endpoints in thousandths, $\alpha,c$ in units $10^{-11}$ and the terms $[j,p,a',w]$. For types 0–5 the parameters $p,a'$ use hundredths. For types 6 and 7 take $s=p/100$ and $a'=0$. Weights use units $10^{-11}$. In the left and right lists add $0.0025/(a/1000)^2$ to $c$, rounded up to these units. In the low, high and end lists add $0.00012/(a/1000)^2$ the same way. These fixed allowances are included in both the scalar inequality and the expectation test.

By Faber–Krahn it suffices to verify (S5) from $5.78/(b/1000)^2$, rounded down to a multiple of $2^{-34}$, to infinity. The cubic Hermite enclosure in §3 of the two-time proof applies with the following changes.

- The rational projection has absolute fourth derivative at most $34/\max(1,y^5)$ since $24\sqrt2<34$.
- Each real-shift term contributes at most $24w_i s/(s+y)^5$. Its value and derivative use rational evaluations rounded outward on the integer scale $10^{15}$.
- For $y\ge2^{20}$ one has $(1+\alpha y)/(1+y^2)\le1/y$ since $\alpha\le0.99$. The real-shift tails cost at most $2^{-20}\sum w_i s_i$ over those types.

## 4. All frequencies, perimeters and angular projections

On a cell $l\le q\le h$ the expectation of the right side of (S5) is at most
$$
 L_0=C_0+B_1t+E q^2+G t^2.
$$
Use the heat bounds in §4 of the two-time proof, with all positive tails taken at the largest $q$. For code 6 use (S3) with $k_0$ the midpoint of the corresponding $k$ interval. For code 7 take the chord of (S2) over $[l^2,h^2]$ in $q^2$. In the negative real test evaluate $-m^2$ and $A$ upward, and use the same upper estimate of $C$ in both terms of $C(t^2-q^2)$ since $t\ge q$. Round the resulting coefficients upward. Disk evaluations use the positive series with integer scale $10^{28}$. For the real test put $x=k_0^2s/4$ and use weights $x^j/(j!)^2$, whose sum is $I_0(w)$ and whose normalized first moment is $wm/2$. The two series have decreasing successive ratios. When the last upper term is one unit and the ratio is at most $1/2$, the sums of the subsequent weights and their first moments are bounded by one unit and $j+2$ units, respectively. These bounds also cover the weighted sum with factors $b_j$.

Write $J=\sqrt2 t+v t^2$. For a feasible point $L_0-\alpha J\ge\operatorname{Re}F>0$. Thus
$$
 |F|^2\le (L_0-\alpha J)^2+J^2.
$$
In the first square replace $\sqrt2$ by a lower bound when $\alpha\ge0$ and an upper bound otherwise. In $J^2$ use an upper bound. The replacements increase both coordinates at every feasible point. As the squared norm of an affine function of $v$, the resulting expression is convex in $v$ and needs checking only at the two endpoints of the row.

For each such endpoint the vector is quadratic in $t$. Use $t_0=q+Dq^3$, where $D$ is now the unscaled threshold, and $t_1=Rq$ for the perimeter bound $R$ below. Under the contradiction hypothesis $k^2d\ge D$, we have $t=(1+d)q\ge q+Dq^3$, hence $t_0\le t\le t_1$. In the quadratic Bernstein basis the control vectors are obtained by replacing $t$ with $(t_i+t_j)/2$ and $t^2$ with $t_i t_j$ for $(i,j)=(0,0),(0,1),(1,1)$. The vector for every intermediate $t$ is a convex combination of these three vectors with weights $(1-u)^2,2u(1-u),u^2$ where $u=(t-t_0)/(t_1-t_0)$. The equal-endpoint case is immediate. Thus each control vector need only have squared norm less than (S4). This also handles negative slopes.

For each vector, the gap is a polynomial of degree at most twelve in $q$. After substituting $q=l+(h-l)z$ the constant plus all negative nonconstant coefficients is a lower bound on $0\le z\le1$. If necessary the code bisects the $k$ interval and reevaluates every bound. Every comparison requires a strictly positive gap.

## 5. Order of use and phase

We can assume $r<1.04$ by [the perimeter test](contact.md), $k^2d<1.365$ by (OT1) of [the two-time heat proof](outer3.md), and $|v|\le2.829$ by the second bound in (OP2) of [the distance proof](outer2.md). This specific bound holds at all $k>0$ by [the inner parallel proof, §1](innerband.md) and [the heat proof, §11](global.md). On each band starting at $k_*=a/1000$, the upper bound is $R=1+\min(0.04,M/k_*^2)$. The parameter $M$ and the number of accepted cells in the [recorded run](verify_outer4-output.txt) are as follows.

| List | $k$ | $v$ | $M$ | Spectral cells | Parameter cells |
|---|---|---|---:|---:|---:|
| [Base](outer4.json) | $[5.09,25.5]$ | $[-2.829,2.829]$ | 1.365 | 164338 | 229 |
| [End](outer4_end.json) | $[25.5,33.5]$ | $[-2.829,2.829]$ | 1.10 | 33760 | 60 |
| [Left](outer4_left.json) | $[5.09,25.5]$ | $[-2.829,-1.38]$ | 1.02 | 37503 | 25 |
| [Right](outer4_right.json) | $[5.09,25.5]$ | $[-0.70,2.829]$ | 1.02 | 17010 | 35 |
| [Low](outer4_low.json) | $[5.09,12]$ | $[-1.38,-0.70]$ | 1.02 | 62823 | 98 |
| [High](outer4_high.json) | $[12,25.5]$ | $[-1.38,-0.70]$ | 1.02 | 49858 | 95 |

The base list gives $k^2d<1.02$ throughout its range. The end list uses the prior $1.10$ bound from (OT2) independently. The left and right lists apply with $D=0$ and give (S1) on the base range. The low and high lists now complete the table. For $22\le k\le25.5$ the table gives $d<0.465/22^2<0.001$. For $25.5\le k\le33.5$ it gives $d<0.575/25.5^2<0.001$. Both are excluded by [the cubic comparison](triples.md), which also excludes all $\omega\ge1100$. The [low-frequency estimate](mixed3.md) excludes $\omega\le26$. Since $5.09^2<26$ and $33.5^2>1100$, this proves the frequency assertion. These uses of earlier results do not require any of the new certificates.

For the phase put $z=k e^{i\pi/4}$ and $W=z I_1(z)/I_0(z)-z+1/2$. The [disk calculation](innerband.md) gives
$$
 kW'=-(2z-1+W)W-\tfrac14,\qquad F_B=(1-1/z)^2-2W/z^2 .
$$
The verifier checks $|W|<0.28/k$ at $k=5.09$ with the series through order 25 and a geometric tail, using the procedure of (IB2). The barrier holds for all larger $k$ since $0.28(\sqrt2-2/k-0.28/k^2)>1/4$. Hence $\operatorname{Re}F_B>0.717$ and $|\operatorname{Im}F_B-\sqrt2 q+q^2|<0.56 q^3$.

Set $D=0.90$. Now $q\le t\le q+Dq^3$ at any remaining contact. The functions $\sqrt2 t-1.38t^2$ and $\sqrt2 t-0.70t^2$ increase over that range because $t<0.205$. Thus (S1) gives
$$
 -(.38+.56q)q^2\le \operatorname{Im}F-\operatorname{Im}F_B
 \le (.30+(\sqrt2D+.56)q-1.40Dq^2)q^2 .
$$
Both absolute bounds are below $0.0237$, and both imaginary parts are below $\sqrt2q$. At equality of moduli,
$$
 (\operatorname{Re}F)^2>0.717^2-2\sqrt2 q\cdot0.0237>0.70^2.
$$
Apply the mean value theorem to the sine between the two arguments, on the same circle. Their difference is bounded by $0.0237/0.70<0.034$.

## Reproduction

With Python 3.10 or later and assertions enabled, run from the directory containing the six data files and [the integer exponential bounds](verify_stronger.py).

~~~sh
python -I -B verify_outer4.py
~~~

No floating-point optimization enters the proof. The optional candidate searches use NumPy and SciPy. The proof concerns only the ranges and necessary conditions stated here.
