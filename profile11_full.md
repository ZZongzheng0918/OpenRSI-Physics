# Optimal spacing in the periodic dense domino model

**Theorem.** In [PC-91313](problem.json), for every admissible periodic profile,
$$
             C[p]\ge 1,\qquad C[p]=1\ \Longleftrightarrow\ p=1
             \quad\text{almost everywhere}.
$$
There is no further restriction on the period, contrast, mean or number of layers. This answers the dense-limit question. The finite-thickness correction in the motivating model is outside the assertion.

The model, basic evolution identities for $L,J$ and earlier perturbation results are due to Xinglang Zhang and Zhiqing Cui in [proposal 12102](https://github.com/OpenRSI-Foundation/physics-commons/issues/12102) and [their accompanying proof](https://github.com/DelicateNorman/domino-spacing-wave/blob/07f3b973be54220ad4c3fae64e2cb280067dd684/proof.md). We rederive the required identities. The new comparison uses a stored integral of the past, two single-crossing tests and a finite polynomial certificate. The [center appendix](domino10_center.md) and the first four executable checks in §6 are parts of this computer-assisted proof.

## 1. The evolving row

Write $dz=p(x)\,dx$ and use dots for $d/dz$. The period in $z$ is $R=\int_0^P p(x)\,dx$. At a fixed past position $y\le x$ put
$$
 A(x,y)=u(x,x-y),\quad g=A^{-2},\quad
 v=\int_y^x A(x,s)^{-2}\,ds,\quad w=L-v.
$$
For fixed $x$, $w$ increases from 0 to $L$ with $dw=g\,dy$. We also write $g(w)$ in this coordinate. It is nondecreasing with $g(L)=1$, since $A_{yy}=p(y)A$, $A(x,x)=1$, $A_y(x,x)=0$. Put
$$
 J=\int_0^L g\,dw,\quad K=\int_0^L (L-w)g\,dw,\quad K_2=\int_0^L (L-w)^2g\,dw.
$$
The first expression agrees with the problem. At a continuity point of $p(x)$, $A_x$ solves the same equation in $y$ with data $(0,-p(x))$ at $x$. Reduction of order gives $A_x=p(x)Av$. At fixed $y$ this implies
$$
 \dot g=-2vg,\qquad \dot v=1/p-v^2,\qquad
 \dot L=1/p-L^2,\qquad \dot w=-w(2L-w).
$$
In particular
$$
 \dot J=1/p-4K,\quad \dot K=J/p-5K_2,\quad
 \dot W=3-2L-W/(pJ),\qquad
 Y=WJ,\quad\dot Y=(3-2L)J-4KY/J.                                \tag{1}
$$
For $K=\int_{-\infty}^x vg^2\,dy$, the boundary term at $y=x$ vanishes and $\partial_z(vg^2)=(1/p-v^2)g^2-4v^2g^2=(1/p-5v^2)g^2$ at fixed $y$. As a check, at $p=1$ we have $J=2/3$ and $K_2=2/15$, giving $\dot K=0$. All states are continuous through jumps. Comparison with $\cosh(\sqrt{\min p}(x-y))$ gives exponential domination at the past end. The formulas, with $0\le v\le L$ and $1/\sqrt{\max p}\le L\le1/\sqrt{\min p}<3/2$, justify absolute continuity and the differentiations almost everywhere, including the limit for $L$. All constants here may depend on the fixed profile.

Define $D=\sqrt{J/W}=J/\sqrt Y$. By periodicity,
$$
 \int_0^R L^2\,dz=P,\qquad PC[p]=\int_0^R D\,dz.                 \tag{2}
$$
Our aim is to construct a periodic absolutely continuous $S$ with $D-\dot S-L^2\ge0$, strictly when $L\ne1$.

## 2. A quantity frozen at each past position

The function $F_0(x)=\exp(\int_0^x ds/L(s))$ satisfies $F_0''=p F_0$ by (1). The Wronskian $F_0'A-F_0 A_y$ equals $F_0(x)/L(x)$. Integrate the derivative of $F_0(y)/A(x,y)$ from $-\infty$ to get
$$
 w=\frac{L(x)F_0(y)}{F_0(x)A(x,y)},\qquad
 \frac gw=\frac1{L(y)}-\frac{A_y}{A}=\frac1{L(y)}+\frac{g_w}{2}.    \tag{3}
$$
For the last equality recall $w_y=g$. Set $f(w)=1/L(y)-1$. This variable is constant as $x$ changes at fixed $y$. The past is retained in the periodic integral
$$
 B_0=\tfrac12\int_0^L\{w^2 f(w)^2-(1-w)^2\}\,dw .
$$
Let $h=L-1$, $t=w/L$, $\alpha(t)=Lf(Lt)$. Then
$$
 -\dot B_0/L^2=\int_0^1(3-2t)t^2\alpha(t)^2\,dt-h^2/2.            \tag{4}
$$
Indeed use $dw=g\,dy$ in the first term. Its derivative gives $h^2/(2p)$ at the new endpoint and the integral of $-(3L-2w)w^2 f^2$ against $dw$ in the interior. The subtracted integral contributes $-h^2\dot L/2$. The boundedness of $f$ and the exponential tail of $g$ justify this calculation without differentiating past jumps.

Define $m,i,j$ to be the moments of $E(t)=g(Lt)-2Lt+L^2t^2$ against $1,1-2t,1-6t+6t^2$ respectively on the unit interval. Solving (3) with $E(1)=h^2$ gives
$$
 E(t)=h^2t^2+2t^2\int_t^1 \alpha(r)r^{-2}\,dr,\quad
 z_*=\begin{pmatrix}m-h^2/3\\ i+h^2/6\\ j-h^2/30\end{pmatrix}
     =\int_0^1 t\alpha(t) q(t)\,dt,\quad
 q(t)=\begin{pmatrix}2/3\\ 2/3-t\\ 2/3-3t+12t^2/5\end{pmatrix}.
$$
The vector identity follows by interchanging the integrals. Put $G_0=\int_0^1 qq^T/(3-2t)\,dt$. Completing the square against $q^TG_0^{-1}z_* /(3-2t)$ bounds the integral on the right of (4) below by $z_*^TG_0^{-1}z_*$. Use the rational $H$ of the [center appendix](domino10_center.md), which proves $0\prec H\preceq G_0^{-1}$ by a geometric series with a diagonal error allowance. Hence
$$
       -c_0\dot B_0/L^2\ge e,\qquad e=c_0(z_*^TH z_*-h^2/2).       \tag{5}
$$

## 3. Pointwise reduction

Let
$$
 a=J/L,\quad b=4K/L^2,\quad c=K_2/L^3,\quad B=b-2a,\quad C=6c-3b/2+a.
$$
The symbol $C$ without an argument is a moment. In the appendix the three raw moments are called $A,B,C$ instead of $a,b,c$. Direct integration gives
$$
 m=a-L+L^2/3,\qquad i=B/2+L/3-L^2/6,\qquad j=C+L^2/30.
$$
Define
$$
 U=3(J-L+1/3),\quad V=6\{1/4+(1-L)(J-L)+K-L^2/2\}.
$$
For any evolving variable $Q$ use $Q_d=\dot Q/L^2$. Differentiating $V/6$ gives $(1-L)(\dot J-\dot L)-J\dot L+\dot K=(1-L)(L^2-4K)+JL^2-5K_2$. Hence by (1),
$$
 U_d=3(1-b),\qquad V_d=6\{(1-L)(1-b)+L(a-5c)\}.
$$
Take the following exact decimals as $c_0$ through $c_{12}$ in order.

    0.0208924 0.0737903 -0.1727095 0.1316324 -0.2189177 0.8162816
    -0.9890485 0.3853301 0.2193209 -0.2683483 -0.5041876 1.0669909 -0.7105650

Set
$$
 \begin{aligned}
 F&=c_1V^2+c_2 UV+c_3U^2+c_4V^3+c_5UV^2+c_6U^2V+c_7U^3,\\
 T&=3/4+c_8V+c_9U+c_{10}V^2+c_{11}UV+c_{12}U^2,\\
 S&=(L-J)/2+3Y/4+(Y-4/9)(T-3/4)+F+c_0B_0,\\
 X&=2a(bT-LaT_d),\\
 Z&=\tfrac23\{(3-2L)aT+L[-4T_d/9+(b+1)/2+F_d-e]\}.
 \end{aligned}                                                     \tag{6}
$$
Now (1) and (5) give
$$
 D-\dot S-L^2\ge D+\frac{J(4KT-J\dot T)}{D^2}-\frac32 LZ
                =D+\frac{L^3X}{2D^2}-\frac32 LZ .
$$
For $X>0$, the minimum in $D>0$ is $\tfrac32 L(X^{1/3}-Z)$. Thus it suffices to prove
$$
       X>0,\qquad X-Z^3\ge0,\quad
       \text{with strict second inequality if }(h,m,i,j)\ne0.       \tag{7}
$$
In the closed box
$$
      |h|\le.08,\quad |m|\le.04,\quad |i|,|j|\le.03                 \tag{8}
$$
this is the center certificate. Its two sign polynomials are $L^3 X$ and $L^3(X-Z^3)$ exactly, as also verified by symbolic substitution. The origin has $X=Z=1$. Away from the origin the proof on (8) divides out the squared radial parameter and checks strict positivity on all faces with a rigorous higher-degree tail bound. No orbit is assumed to remain in (8).

## 4. Necessary geometric constraints

Use $\xi=v/L=1-t$ and $\gamma(\xi)=g(L(1-\xi))$, so the first three moments on $[0,1]$ are $a,b/4,c$. Let $k=2/3$ and $\mu=kL\in(0,1)$. The following box contains all possible coordinates:
$$
 (L,a,B,C)\in[0,3/2]\times[1/4,1]\times[-1/2,0]\times[-1/8,1/8].    \tag{9}
$$
Indeed, the sharper mass bounds follow below. For $B,C$ express the nonincreasing function $0\le\gamma\le1$ by integrating the indicators of its superlevel intervals $[0,s]$. For such a step the corresponding moments are $2s^2-2s$ and $2s^3-3s^2+s$, the latter bounded in magnitude by $1/(6\sqrt3)<1/8$.

For $s\in[0,1]$ let $r=1-s$, $M=1-\mu^2s^2$. Define the lower comparison family
$$
 \gamma_s^-=\begin{cases}
 1-\mu^2\xi^2,&\xi\le s,\\
 2\mu(1-\xi)+(M-2\mu r)(1-\xi)^2/r^2,&\xi>s.
 \end{cases}
$$
Use only the first line if $s=1$. Then $\gamma-\gamma_s^-$ changes sign at most once, from nonpositive to nonnegative, at some $\ell\in[s,1]$, with endpoints allowed. To see this write $\sigma=-A_y/A$. Riccati comparison in backward distance gives $\sigma\ge k\tanh(k(x-y))\ge k^2 v$, using $A\ge\cosh(k(x-y))$. Thus $g_v=-2\sigma\le-2k^2v$ and $\gamma\le1-\mu^2\xi^2$. From (3) also $g_v\ge-2g/(L-v)+2k$. Therefore $(\gamma-2\mu(1-\xi))/(1-\xi)^2$ is nondecreasing on $[0,1)$. This proves the assertion and also $\gamma\ge\gamma_0^-$.

For $0\le s\le1-\mu$ the upper comparison family is
$$
                   \gamma_s^+=(1-s\xi)^2-\mu^2\xi^2.
$$
Here $\gamma-\gamma_s^+$ changes from nonnegative to nonpositive at some $\ell\in[0,1]$. Indeed for $G=\sqrt\gamma$ and $H_+=\sqrt{\gamma_s^+}$ on $[0,1)$ one has
$$
 G''=-L^2 p(y)G^{-3},\qquad H_+''=-\mu^2 H_+^{-3}.
$$
These follow from $G'=L A_y$ and direct differentiation. Both start at one, and $G-H_+$ is strictly concave on each interval where negative. Its derivative is continuous at every jump of $p$. A negative interval therefore cannot have zeros at both ends in $[0,1)$, proving the asserted crossing, including the case of constant sign.

For clarity the three integrals of each comparison profile are listed here. Denote them by $a_s,d_s,c_s$ (weights $1,\xi,\xi^2$). For the lower family integrate the two polynomials to obtain
$$
 \begin{aligned}
 a_s&=[1+\mu+(1-\mu)(2s+\mu s^2)]/3,\\
 d_s&=[6s^2-3\mu^2s^4+4s(Mr+\mu r^2)+Mr^2+2\mu r^3]/12,\\
 c_s&=s^3/3-\mu^2s^5/5+2\mu(r^2/2-2r^3/3+r^4/4)
                         +(M-2\mu r)r(1/3-r/2+r^2/5).
 \end{aligned}
$$
For the upper family they are
$$
  1-s+(s^2-\mu^2)/3,\qquad 1/2-2s/3+(s^2-\mu^2)/4,\qquad
  1/3-s/2+(s^2-\mu^2)/5 .
$$

**Mass and first moment.** By $\gamma_0^-\le\gamma\le\gamma_1^-$,
$$
               (1+\mu)/3\le a\le1-\mu^2/3.                         \tag{10}
$$
Each family covers this mass interval. At equal mass, integrating the difference times $\xi-\ell$ gives $b\ge4d_s$ for the lower family and $b\le4d_s$ for the upper family. The lower graph $4d_s-2a_s$ as a function of $a_s$ is convex since its derivative is $3s-1$ and $a_s$ increases. All its tangent lines thus give
$$
 B\ge(3s-1)a-s-s^2+\mu(1-s)^3/3+\mu^2s^3/3,\quad 0\le s\le1.       \tag{11}
$$
For the matching upper parameter $s$, direct substitution gives
$$
              B\le a-1+s/3,\qquad 3a-3+\mu^2+3s-s^2=0.            \tag{12}
$$

**Second moment without mass matching.** For an arbitrary parameter in the allowed range let $\Delta a=a-a_s$, $\Delta d=b/4-d_s$, $\Delta c=c-c_s$. For the lower family
$$
  \Delta c-\ell\Delta d\ge0,\qquad
  \Delta c-(1+\ell)\Delta d+\ell\Delta a\le0.                      \tag{13}
$$
Integrate the profile difference times $\xi(\xi-\ell)$ and $(\xi-1)(\xi-\ell)$ respectively. Both inequalities reverse for the upper family. The same single-crossing argument works with either sign constant almost everywhere. Each test is affine in $\ell$, so a strict violation at both endpoints of the appropriate crossing interval rules out that profile. This step allows the second moment to constrain the history even far from the uniform state.

## 5. Finite verification on (9)

The [net generator](profile11_net.py) uses rational arithmetic to expand (6) and convert to the common tensor Bernstein basis of degrees $(6,4,3,2)$ after affinely mapping the four unit intervals to (9). For degree $d$ the coefficients of the monomial of degree $j$ at index $k$ are $\binom{k}{j}/\binom{d}{j}$, zero for $k<j$, by the binomial theorem. The [initial net](profile11_net.json) stores $2^{36}$ times the coefficients, rounded down for $X$ and up for $Z$. Each array has 420 entries in lexicographic order with last index fastest.

The [tree verifier](profile11_check.js) recursively proves (7). Each node is either split into both closed halves of an axis, removed by a necessary constraint, transferred entirely to (8), or certified strictly by its coefficient bounds. Here are the precise acceptance tests.

1. **Geometry.** Let $l,L_+$ be the ends of the $L$ interval, $u=2l/3$, $v_+=2L_+/3$. For (10) and (11) use $\mu\ge u$, and choose the endpoint of the mass interval minimizing the tangent. For (12) let $y$ be the lower endpoint of $B$ and $A_+$ the upper endpoint of $a$. Set $\delta=3(y-A_++1)$. Necessarily $\delta\le s-3(A_+-a)\le1$. If $\delta>0$, the derivative of $3s-s^2$ on $[0,1]$ is at least one, so
$$
              3A_+-3+u^2+3\delta-\delta^2\le0 .
$$
This justifies using the mass endpoint in both places. For (13) take $(k,f)=(\ell,0)$ or $(1+\ell,\ell)$. The quantity to compare with $6(c_s-kd_s+fa_s)$ is
$$
  6c-6k b/4+6fa=C+(3/2)(1-k)B+(2-3k+6f)a.
$$
Use the box extrema of this linear form. For fixed $s,k,f$ the comparison value is quadratic in $\mu$. Enclose it by the minimum and maximum of the endpoint values and the middle Bernstein coefficient, twice the midpoint value minus half the sum of endpoint values. For the upper profile $s$ is clipped to $[0,1-v_+]$ before testing. The four tags L1, L2, U1, U2 encode the two inequalities for the two families. Every exclusion requires a strict contradiction.

2. **Transfer.** The formulas after (5) enclose $h,m,i,j$ on each box. For $m$ use monotonicity of $-L+L^2/3$ on $[0,3/2]$. For $i$ bound the linear and quadratic terms separately. A successful transfer requires inclusion in (8) in all four coordinates.

3. **Arithmetic of the first two tests.** The floating-point function named *status* is only a search heuristic. Every proposed removal or transfer passes through *verify*, which performs the indicated proof with integers in units of $1/(2^{400}3^{20}5^{12})$. Scaled multiplication and division check zero remainder. A proposed envelope parameter is quantized to a dyadic rational and verified in its allowed range. Any failed check halts the proof. The dyadic box endpoints are exact. The weighted widths start at $(1.5,1.5,1.5,1.25)$ and the largest is halved at each split. Thus each block of four splits bisects each axis once. Even at the depth cap of 76 the endpoint denominators divide $2^{22}$.

4. **Strict polynomial comparison.** Put $S_0=2^{36}$ and denote paired scaled bounds by $x_j,z_j$. It suffices that $x_j/S_0>\max(0,z_j/S_0)^3$ for every $j$. Indeed the Bernstein basis functions are nonnegative and sum to one. Jensen's inequality for the convex increasing function $\max(0,t)^3$ gives both strict inequalities in (7). For $z_j>0$ the program compares $2^{72}x_j$ and $z_j^3$ directly using arbitrary-precision integers. All $x_j$ must be strictly positive.

5. **Refinement.** Midpoint de Casteljau subdivision preserves enclosures because every averaging weight is positive. When averaging integers $a,b$ use $\lfloor(a+b)/2\rfloor$ for lower bounds and $\lfloor(a+b+1)/2\rfloor$ for upper bounds. The initial magnitudes are checked below $2^{49}$ and these bounds never increase. Sums, division by two and directed rounding are exact. Failure to certify by the depth or node cap throws an exception.

## 6. Replay and conclusion

From this directory use stock Python 3.12 and Node.js with BigInt support. The first command checks the center, the second regenerates and compares the initial net, the third verifies the change of variables by polynomial identities, and the fourth checks every node of the exterior tree.

~~~text
python -I -B domino10_center.py
python -I -B profile11_net.py
python -I -B domino10_center_link.py
node profile11_check.js
python -I -B profile11_crosscheck.py
python -I -B profile12_dynamics.py
~~~

The fifth is a redundant [cross-check](profile11_crosscheck.py) of the envelope integrals, the tangent and upper formulas, and all 840 directed roundings by direct tensor summation. The geometric identities are polynomials of degree at most five in $s$ and two in $\mu$ after integration cancels the factors of $r$ in the denominator. Hence the $7\times4$ rational grid suffices. Its [output](profile11_crosscheck.txt) confirms both tests.

The sixth command [rebuilds the derivative](profile12_dynamics.py) from (1) and the thirteen decimal coefficients read directly from this file. The Gram matrix is inverted independently by cofactors. Use the bound (5) in the original derivative of $S$, keeping $\dot L,\dot J,\dot K,\dot W$ separate. The remaining expression $-\dot S-L^2$ with this substitution is affine in $D^{-2}$. Evaluations at $D=1,2$ recover its two coefficients. Evaluating at $p=1/2,7/4$ also checks cancellation of the terms affine in $1/p$. After cancellation and division by the indicated powers of $L$, the coordinate degrees are at most $(6,4,3,2)$ as detailed in the script. Equality with (6) on a tensor grid of $7\cdot5\cdot4\cdot3=420$ distinct nodes therefore proves the polynomial identities by successive univariate interpolation. The [recorded checks](profile12_dynamics.txt) supplement the sign tests above.

The [center check](domino10_center.txt) gives 197 accepted patches of maximum depth 5. The [normalization check](domino10_center_link.txt) gives two exact identities. The [exterior run](profile11_check.txt) visits 75,655 nodes with 14,115 strict Bernstein leaves, 23,687 geometric exclusions and 26 transfers to the center, at maximum depth 37. These counts satisfy the full binary tree identity. Only the proof checks are needed. Fitting the coefficients and simulating a wave play no role in their verification.

This establishes (7) everywhere needed. Integrating the resulting $D-\dot S-L^2\ge0$ over a period and applying (2) proves $C[p]\ge1$. Equality implies $L=1$ almost everywhere and hence everywhere by continuity. Equation (1) then forces $p=1$ almost everywhere. Conversely, for $p=1$ the row is $\cosh t$, $L=1$, $J=W=2/3$, and $C[p]=1$. Thus no repeated pattern improves the best uniform dense-limit speed.
