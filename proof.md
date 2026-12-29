# Finite-target localization and a strictly positive cost variation

[PC-91296](https://openrsi.foundation/openrsi-physics/commons/p/PC-091296/) · Zongzheng Zhang · Tsinghua University

The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/11659) gives a feasible upper bound below 0.02763 at the specified target. Section 10 of the [supporting note](https://github.com/DelicateNorman/odd-swimmer-locking/blob/866f232b5812b29cb4871fe5a170659f90ea574c/proof.md) gives an endpoint test conditional on two differential hypotheses. Here we prove the free-cost hypothesis at that target and obtain a quantitative confinement region for *every* repeated candidate competitive with the bound. The calculations keep all harmonics.

**Theorem.** Let $z=(s,d)^T$ with $s=(\alpha_-+\alpha_+)/2$ and $d=(\alpha_--\alpha_+)/2$. For any $H^1$ stroke of period $\tau=\pi/4$ and full-horizon cost $J\le0.02763$,
$$
 z(t)^T\begin{pmatrix}4&-1\\-1&14\end{pmatrix}^{-1}z(t)
 <0.0175,\qquad
 |\alpha_\pm(t)|<0.60\quad\hbox{for all }t.
$$
If it is not identically zero, $\left.\partial_\rho J[\rho z]\right|_{\rho=1}>0$. The derivative here is on closed shapes before imposing displacement. In particular, at a common minimizer the horizontal endpoint derivative on all half-shift-odd variations must vanish. A nonzero such derivative would give a regular equality constraint locally fixing the sign, hence a multiplier. Shift invariance of cost makes its derivative zero on these odd variations, forcing a zero multiplier, in contradiction to the radial derivative.

## 1. Resistance and coordinates

Use the body velocities $U_x,U_y,o$ of the middle link and $v=\dot z$. Let $R$ be the resistance for these five rates. Use
$$
 L=\begin{pmatrix}1&-3/5\\3/5&1\end{pmatrix},\quad
 \kappa=34/25,\quad
 D=\tfrac12(R_{zz}-R_{zr}R_{rr}^{-1}R_{rz}),\qquad
 u_z=z+L^TDv/\kappa,\quad J=\int_0^{2\tau}|u_z|^2.
$$
The subscript $r$ means the first three velocities. Substitution of $\alpha_\pm=s\mp d$ gives these formulas directly from the physical equations. The sign flip of the skew part of the physical stiffness under the coordinate change is included. The input in shape coordinates is half the sum and half the difference of the original inputs. Positive definiteness follows since zero drag requires every velocity on every rod to vanish.

Write $a=\tan(\alpha_-/2)$ and $b=\tan(\alpha_+/2)$. For $j=-1,1$, take $t=a,b$ respectively. Define the row
$$
 g_j=\frac{(-4jt,\ 2(1-t^2),\ j(3+t^2),\ 2(1+t^2),\ -2j(1+t^2))}
                 {2(1+t^2)}.
$$
Then $R=R_0+\sum_j g_j^Tg_j$, with $R_0$ of diagonal $(3,4,0,-2/3,-2/3)$ and symmetric off-diagonal entry $2/3$ between $o$ and $\dot d$, all others zero. Indeed let $h$ be the projection of the hinge velocity $U+j o e_y/2$ on the outer normal and $m=j o+\dot s-j\dot d$. The integrated outer drag is the squared hinge speed plus $(h+m)^2-m^2/3$, and $h+m$ is the row $g_j$ applied to the rates.

## 2. Two periodic differential inequalities

Write $C=D^{-1}L$ so $\dot z=C(u_z-z)$. For $W>0$, $P=W^{-1}$ and $V=z^TPz$, completing a square gives
$$
 \dot V+\lambda V\le |u_z|^2
 \quad\text{if}\quad
 PC+C^TP-PCC^TP-\lambda P\succeq0 .
$$
Congruence by $WD$ reduces the matrix test to
$$
 LWD+DWL^T-\kappa I-\lambda DWD\succeq0. \tag{1}
$$
The exact tests below prove (1) for these choices.

| Domain | $W$ listed as $W_{11},W_{12},W_{22}$ | $\lambda$ |
|---|---|---|
| All shapes | $11,-3,17$ | $13/10$ |
| $\lvert a\rvert,\lvert b\rvert\le1/2$ | $4,-1,14$ | $2$ |

No initial amplitude bound is assumed in the first line. Integrate from $t-\tau$ to $t$, using periodicity and cost $J/2$ on that interval. This gives
$$
 V(t)\le\frac{J/2}{1-\exp(-\lambda\tau)}.
$$
By Cauchy–Schwarz, $(s\pm d)^2\le(W_{11}+W_{22}+2|W_{12}|)V$. The first line gives $|\alpha_\pm|<0.9$, so $|a|,|b|<1/2$ since $\tan(0.45)\le(0.45-0.45^3/6+0.45^5/120)/(1-0.45^2/2)<1/2$. The second line then gives $V<0.0175$ and $|\alpha_\pm|<0.60$, hence $|a|,|b|<1/3$. For the exponential bounds use $\pi>3.12$ and the degree-seven positive Taylor sums at $1$ and $1.56$, respectively.

## 3. Cost derivative

Let $B$ denote the derivative of $D(\rho z)$ at one. It equals
$$
 B=(h(a)a\partial_a+h(b)b\partial_b)D,\qquad
 h(t)=\frac{(1+t^2)\arctan t}{t},\quad h(0)=1.
$$
The integral formula for $\arctan$ gives $1\le h\le10/9$ throughout the smaller box. Set $H=\operatorname{diag}(8/25,7/100)$ and $G=L^T(D+B/2)-H$. Half the derivative of $J$ is the integral of
$$
 |z|^2+\frac2\kappa z^T G v+
 \frac1\kappa v^T[D^2+(DB+BD)/2]v.
$$
Indeed the omitted term integrates to zero since $2z^THv=(z^THz)'$. Differentiation under the integral is valid by smoothness on bounded shape sets and the square integrability of $v$. Completing a square in $z$ gives the sufficient condition
$$
 D^2+(DB+BD)/2-G^T G/\kappa\succ0. \tag{2}
$$
We certify (2) separately at all four combinations of endpoint values of $h(a),h(b)$ for every shape in the box. Before completing the square, the quadratic form is affine in those two values. Convex interpolation therefore proves strict positivity for all their actual values. Its integral is positive unless $z=0$ almost everywhere.

## 4. Independent reproduction of the polynomial tests

Run `python -I -B verify.py` with Python 3.7 or later. The program uses only integers and fractions.

1. Put $\rho=(1+a^2)^2(1+b^2)^2$. Every minor of $R$ multiplied by $\rho$ is polynomial of degree at most four **in each variable**. Each rank-one update enters any minor at most linearly by column multilinearity. Thus evaluation at the $5\times5$ grid of integers from $-2$ to $2$ and exact cardinal interpolation determine all needed polynomials. In `values` the matrix is $12\rho R$. Dividing each order-$m$ minor by $\rho^{m-1}$ gives $12^m\rho$ times the corresponding minor of $R$. The three bordered order-four minors divided by **24** times the leading order-three minor yield $D=N/d$ by Schur complementation. All entries share the same positive denominator.
2. For (1) multiply by $d^2$, obtaining bidegree at most $(8,8)$. For (2) the numerator of $B$ over $d^2$ follows by the quotient rule, with Euler derivatives preserving bidegrees. Multiply (2) by $d^4$ to obtain bidegree at most $(16,16)$. For each symmetric matrix test its first diagonal entry and its determinant by Sylvester's criterion.
3. On a bounded box set each variable to $R(2t-1)$, $0\le t\le1$. For a power $i$ in degree $n$ homogenize by $1=(t+(1-t))^{n-i}$. Coefficient $k$ in the Bernstein basis then uses the signed binomial convolution in `transform` divided by $\binom nk$. The implementation clears a common positive denominator. For the global test use each sign of $t/(1-t)$ and multiply by $(1-t)^n$ separately in each variable. The resulting basis coefficients are the signed power coefficients divided by $\binom nk$. This covers all finite chart values. Continuity gives (1) also at omitted odd multiples of $\pi$.
4. Positive coefficients suffice because Bernstein basis functions are nonnegative and sum to one. Where needed, midpoint de Casteljau subdivision in alternating coordinates gives smaller rectangles with exact integer coefficients up to a positive common factor. Every rectangle must pass. The global test takes 16 leaves for each minor. The second box and each of the four derivative tests accept both minors on a single box.

This yields a necessary condition for equality of the two optima. Continue with the [endpoint obstruction](endpoint.md) and [the full proof](SOLUTION.md).
