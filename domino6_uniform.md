# A period-independent region of strict optimality

For [PC-91313](problem.json) put $z=\int_0^x p(y)\,dy$, $R=\int_0^P p(y)\,dy$, and use normalized period averages $\langle\cdot\rangle=R^{-1}\int_0^R(\cdot)\,dz$. Write a dot for differentiation in $z$.

**Theorem.** For every allowed profile, of any period and with any number of layers, suppose only that
$$
                  \eta=\|L-1\|_\infty\le10^{-5}.
$$
Then
$$
           C[p]\ \ge\ 1+\frac{\langle(L-1)^2\rangle}{250\langle L^2\rangle}.
                                                               \tag{1}
$$
In particular equality with one requires $p=1$ almost everywhere. No upper bound for $p$, or smallness of its variation about $1$, is imposed. This condition and [the short-period test](domino_short.md) are separate sufficient tests.

It suffices, for example, that $(1+10^{-5})^{-2}\le p\le(1-10^{-5})^{-2}$ by constant comparison. The theorem also covers arbitrarily large contrast at arbitrarily long fundamental period. For example take $p=1$ except for one short layer with value $A>1$ and width $d$, repeated with period $P>1+d$. The periodic $L$ is at most one, increases toward one on the unit background, and has loss at most $Ad$ in the layer by $L_x=1-pL^2$. On the background $(1-L)_x=-(1+L)(1-L)$, so $\eta\le Ad/(1-e^{-1})$. Take $Ad\le5\cdot10^{-6}$.

Zhang and Cui's [problem and earlier perturbation result](https://github.com/OpenRSI-Foundation/physics-commons/issues/12102) and [mechanical note](https://github.com/DelicateNorman/domino-spacing-wave/blob/07f3b973be54220ad4c3fae64e2cb280067dd684/proof.md) motivate the question. The following argument proves a uniform stability estimate in the variable $L$ from the evolution equations. Its error is controlled relative to $\langle(L-1)^2\rangle$ even for arbitrarily sharp jumps in $p$. It does not assume a fixed perturbation shape.

## 1. The geometric response

Set $h=L-1$, $J_0=2/3$, $j=J/J_0-1$ and $k=4K-1$ in [the moving-coordinate equations, §§1 and 3](domino_short.md). We use the original scale throughout. In particular
$$
 \dot L=1/p-L^2,\quad \dot J=1/p-4K,\qquad
 \langle4K\rangle=\langle L^2\rangle=P/R,\quad
 C[p]=\frac{\langle\sqrt{J/W}\rangle}{\langle L^2\rangle}.
$$
For causal kernels write $(A*h)(z)=\int_0^\infty A(t)h(z-t)\,dt$ with periodic continuation. Define
$$
 A(t)=\frac{16e^{-4t}}{3(1+e^{-2t})^3},\quad
 j_1=\tfrac32(h-A*h),\qquad k_1=\tfrac83 h+A'*h.
$$
Then in either norm $a=2,\infty$, using normalized measure,
$$
 \|j-j_1\|_a\le27\eta\|h\|_a,\qquad
 \|k-k_1\|_a\le74\eta\|h\|_a .                               \tag{2}
$$

To prove this use $w=L-v$, $g=U^{-2}$ as in the linked proof. In $0<w\le L$,
$$
 J=\int_0^L g\,dw,\qquad K=\int_0^L(L-w)g\,dw,\qquad
 \mathcal P_L g=0,\quad g(z,L)=1,\quad
 \mathcal P_L=\partial_z-w(2L-w)\partial_w+2(L-w).
$$
Let $g_0=2w-w^2$, $\tau=\operatorname{arctanh}(1-w)$ and set
$$
 I(z,\tau)=\int_0^\tau e^{-2(\tau-s)}h(z-s)\,ds,\qquad
 e_1(z,w)=-2g_0(w)I(z,\tau).
$$
The oriented integral also defines $e_1$ for $1<w\le L$. We have $g_0=\operatorname{sech}^2\tau$, $(\partial_z+\partial_\tau)I=e^{-2\tau}h(z)$ and $g_0 e^{-2\tau}=w^2$. Thus $\mathcal P_1 e_1=-2hw^2$ while $\mathcal P_L g_0=2hw^2$. Since $I_\tau=h(z-\tau)-2I$,
$$
 w(e_1)_w-e_1=2w h(z-\tau)+e_1,\qquad
 \mathcal P_L(g-g_0-e_1)=2h\,[2w h(z-\tau)+e_1].
$$
The important feature is that the right side contains no derivative of $h$. Also $|e_1|\le\eta$ throughout, since $|2I|\le\eta|1-e^{-2\tau}|$ and $e^{-2\tau}=w/(2-w)$. At the moving boundary $|e_1(z,L)|\le2\eta|h|/(1-\eta)$.

For $e_2=g-g_0-e_1$ let $N=\int_0^L e^w|e_2|\,dw$. The boundary has $|e_2(z,L)|\le3.1\eta|h|$. Integration by parts as in [the short-period proof, equation (4)](domino_short.md) yields
$$
 (\partial_z+.99)N\le
 2\eta|h|\int_0^L e^w(2w+1)\,dw+3.1\eta e^L |h|(\dot L+L^2).
$$
Indeed the damping $4(L-w)+w(2L-w)$ decreases to $L^2\ge.99$ and the inflow coefficient $\dot L+L^2=1/p$ is positive. On a truncation $w\ge\epsilon$ the other boundary term is nonpositive. The bounded fields and finite profile permit passage to zero in the integrated inequality.

Put $B(h)=3.1\eta\int_0^h e^{1+t}|t|\,dt$. Then $|B|\le4.3\eta h^2$ and the term containing $\dot L$ is $\dot B$. Writing $b=1+10^{-5}$, the exponential convolution estimate for $N-B$ gives
$$
 \|N\|_a\le\eta\|h\|_a\left[
 \frac{2((2b-1)e^b+1)+3.1e^b b^2}{.99}+8.6\eta\right]
 \le17\eta\|h\|_a .
$$
The convolution from the infinite past is valid on periodic extensions and has norm at most $1/.99$ in both spaces.

On $0<w<1$ substitution of $\tau$ and Fubini give
$$
 \int_0^1 e_1\,dw=-A*h,\qquad
 4\int_0^1(1-w)e_1\,dw=A'*h,
$$
since $A(t)=2\int_0^\infty e^{-2u}\operatorname{sech}^4(t+u)\,du$ by elementary integration. The integrals of $g_0$ and $4(L-w)g_0$ to $L$ equal $2/3+h-h^3/3$ and $1+8h/3+2h^2-h^4/3$. Also $\int A=1/3$, $\int |A'|=2/3$. In the $J$ integral, moving the upper endpoint of the $e_1$ term from 1 to $L$ costs at most $\eta|h|$. In the $4K$ integral the corresponding cost is at most $4\eta h^2$, plus $4|h||A*h|$ for changing the weight on $[0,1]$. Including $N$ and $4bN$ for the two residual terms gives (2).

## 2. Energy estimates and cancellation of linear terms

Set $y=WJ/J_0^2-1$. The exact equation and its linear response are
$$
 J_0\dot y=(1-2h)(1+j)-\frac{(1+k)(1+y)}{1+j}=:G,\qquad
 (1+J_0\partial_z)y_1=2j_1-2h-k_1,
$$
with periodic boundary conditions. We have
$$
 \|j\|_a\le2.1\|h\|_a,\quad
 \|k\|_a,\ \|y\|_a\le3.4\|h\|_a,\quad
 \|y-y_1\|_a\le166\eta\|h\|_a.                               \tag{3}
$$
Indeed the bounds on the linear fields $j_1,k_1$ are $2,10/3$, by their kernels. For $y_1$ use $2j_1-2h-k_1=-5h/3-3A*h-A'*h$ and the unit integral of the exponential inverse, giving $10/3$. With $d=(1+k)/(1+j)\ge.999$, the equation for the difference is
$$
 (J_0\partial_z+d)(y-y_1)
 =2(j-j_1)-(k-k_1)-2hj+\frac{(k-j)(j-y_1)}{1+j}.
$$
The positive inverse is dominated by the exponential inverse for constant $.999$ of norm $1/.999$. Thus the relative error constant is at most
$(54+74+4.2+5.5(2.1+10/3)/.999)/.999<166$.

Define the quadratic form
$$
 Q(h,j,k,y)=-h^2/2+hj+j^2/2-kj/2-jy+ky/2+3y^2/8 .
$$
Then
$$
 \left|\langle\sqrt{J/W}-L^2\rangle-
                \langle Q(h,j_1,k_1,y_1)\rangle\right|
 \le1600\eta\langle h^2\rangle.                               \tag{4}
$$
In fact subtract the zero-average terms $G/2+(k-2h-h^2)/2$ from $(1+j)/\sqrt{1+y}-L^2$. All linear terms vanish, and the quadratic part is $Q(h,j,k,y)$. The remaining error is bounded pointwise by
$$
 \tfrac38 |j|y^2 +.32(1+|j|)|y|^3+
 \frac{|k-j|\,|j-y|\,|j|}{2(1+j)} .
$$
This uses the third-order Taylor remainder of $(1+y)^{-1/2}$ and the exact expression for $G$. Its mean is at most $56\eta\langle h^2\rangle$ by (3). Replacing $j,k,y$ in $Q$ by their linear fields costs at most
$(8.2\cdot27+2.75\cdot74+6.35\cdot166)\eta\langle h^2\rangle$
by Cauchy along the segment between the fields, using the three partial derivatives of $Q$. This proves (4).

## 3. A frequency bound independent of period

We prove
$$
               \langle Q(h,j_1,k_1,y_1)\rangle
                     \ge \tfrac1{50}\langle h^2\rangle.           \tag{5}
$$
For a mode $e^{i\omega z}$ write $F=X+iY=\widehat A(\omega)$, with transform using $e^{-i\omega t}$. The multipliers of $j_1,k_1,y_1$ are
$$
 u=\tfrac32(1-F),\qquad v=2+i\omega F,\qquad
 w=\frac{2u-2-v}{1+2i\omega/3}.
$$
Use the real quadratic symbol
$$
 q=-1/2+\Re u+|u|^2/2-\Re(v\bar u)/2-\Re(u\bar w)+\Re(v\bar w)/2+3|w|^2/8.
$$
Let $D=-A'$ and $P_*=-A'-A$. Substitution, with $a=\Re(i\omega F)=2/3-\Re\widehat D$, gives the identity
$$
 (1+4\omega^2/9)q=
 3/2-2a+\tfrac38|\omega F|^2+
 \omega^2\left(\tfrac1{18}+\tfrac13\Re\widehat P_*\right).        \tag{6}
$$
In particular the high-frequency sign reduces to a single cosine-transform estimate.

Write $r=\tanh t$ for this paragraph. Then
$$
 A=\tfrac23(1-r)^2(1+r),\quad
 D=A(1+3r),\quad P_*=3rA .
$$
For $B_d=A(d+3r)$ with $d=1,0$ respectively, the derivative is $A(3-d-3(1+d)r-12r^2)$. Each function increases to one maximum and then decreases. Its mass is $(1+d)/3$ and the mass up to $t$ is
$$
             \tfrac23 d(r-r^2/2)+r^2-\tfrac23 r^3 .
$$
Consequently, at the maximizing point $t_m$,
$$
 I_d=\int_0^\infty t(B_d')_+\,dt=t_m B_d(t_m)-\int_0^{t_m} B_d(t)\,dt,
 \qquad I_1<.013,\qquad I_0<.054.
$$
The respective maximizing $r$ lie in $[.2287,.2288]$ and $[.3903,.3904]$. Use the upper endpoint in $t_m\le r+r^3/3+r^5/(5(1-r^2))$ and $d+3r$, and the lower endpoint in the decreasing factor $A$ and the increasing mass.

The bound $\operatorname{sinc}x=\sin(x)/x\ge-.22$ holds on the real line. Indeed for $x\ge\pi$, $\sin x=-\sin(x-\pi)$ and one only needs $x\le1/.22$. For $v=.22$ the maximum of $\sin s-vs$ on $[0,\pi]$ is $\sqrt{1-v^2}-v\arccos v<v\pi$ by $\arccos v>4/3$ and $\pi>3.14$. Other $x$ follow from symmetry and the sign on $[0,\pi]$, taking the continuous value at zero. Thus
$$
 \Re\widehat B_d
 =\int_0^\infty -t B'_d(t)\operatorname{sinc}(\omega t)\,dt
 \ge -.22(1+d)/3-1.22 I_d .
$$
For $d=1$ this gives $a<.84$, so $3/2-2a+3a^2/8>1/50$. For $d=0$ it gives $1/18+\Re\widehat P_*/3>4/(9\cdot50)$. Since $|\omega F|^2\ge a^2$, (6) proves $q\ge1/50$ for every real frequency, including zero. Parseval proves (5) for any period. The linear fields are bounded convolution operators on the periodic $L^2$ space.

Combining (4) and (5) gives the coefficient $1/50-1600\cdot10^{-5}=1/250$ in (1). If $C[p]=1$, continuity forces $L=1$ everywhere, and its differential equation then gives $p=1$ almost everywhere.

## Checks and scope

Run `python -I -B domino6_check.py` using standard Python. [The checker](domino6_check.py) expands (6) in the independent variables $\omega,X,Y$ over the rationals, checks the sinc and unimodal bounds by rational endpoint estimates, and verifies the scalar margins. It does not discretize frequencies or integrate a finite selection of waveforms. The evolution and error inequalities are analytic.

29 December 2026 UTC. Using $L$ in the $z$ coordinate removes dependence on the amplitude of its derivative. The equilibrium response along a geometric characteristic has an explicit causal kernel. Retaining the first-order energy field allows a positive uniform Fourier bound. A fixed-weight Hölder test alone can lose this margin at intermediate frequencies. The constants were chosen for a direct bound on the nonlinear remainder. Large excursions of $L$ outside both available sufficient tests remain unresolved.
