# A short-period theorem without a contrast bound

For [PC-091313](problem.json) let
$$
 R=\int_0^P p(x)\,dx,\qquad
 \langle F\rangle=R^{-1}\int_0^P p(x)F(x)\,dx,\qquad
 T=R\langle L\rangle .
$$
Define
$$
 m_2=\frac{\langle(L-\langle L\rangle)^2\rangle}{\langle L\rangle^2},
 \qquad r=\frac{\langle LJ\rangle}{\langle J\rangle}.
$$

**Theorem.** If $T\le10^{-3}$ then
$$
             C[p]^2\ \ge\ \frac{1+0.07m_2}{r^2(3-2r)}\ \ge\ 1 .       \tag{1}
$$
Equality with one occurs only for $p=1$ almost everywhere. The condition can also be written $T=\int_0^P dx/L(x)$. In particular $P\sqrt{\max p}\le10^{-3}$ suffices. There is no limit on the number of layers or the ratio of maximum to minimum gap. This is a sufficient short-period condition. The proof does not answer the question for every period.

We first eliminate the energy equation from a sufficient inequality valid at any period. Then we use an evolution estimate in a moving variable to control the short-period regime. Constants have been chosen for slack.

## 1. Evolution identities

Use time $z=\int_0^x p(\xi)d\xi$ of period $R$ and a dot for $d/dz$. For a fixed past point $y\le x$ put
$$
 U(x,y)=u(x,x-y),\qquad
 v(x,y)=\int_y^x U(x,\xi)^{-2}\,d\xi .
$$
The solution $U$ satisfies $U_{yy}=p(y)U$, $U(x,x)=1$ and $U_y(x,x)=0$. Its derivative in $x$ solves the same equation in $y$ with value zero and derivative $-p(x)$ at $y=x$. Reduction of order gives $\partial_x U=p(x)U v$. Thus at fixed $y$,
$$
 \dot v=1/p-v^2,\qquad (U^{-2})^{\boldsymbol{\cdot}}=-2v U^{-2}.
$$
All identities hold almost everywhere, with continuous states at jumps. Comparison to the constant minimum gap gives exponential tails, and $0\le v\le L$ bounds the parameter derivatives of the integrands by integrable functions at fixed profile. Define
$$
 K=\int_{-\infty}^x v U^{-4}\,dy,\qquad
 K_2=\int_{-\infty}^x v^2 U^{-4}\,dy .
$$
Differentiating and taking the infinite-past limit yields
$$
 \dot L=1/p-L^2,\quad
 \dot J=1/p-4K,\quad
 \dot K=J/p-5K_2,\quad
 \dot W=3-2L-W/(pJ).                                             \tag{2}
$$
In particular $M:=\langle L^2\rangle=P/R=4\langle K\rangle$. Integrating $(\log L)'=1/L-pL$ in the original variable proves the formula for $T$. The comparison $L\ge1/\sqrt{\max p}$ gives the simpler sufficient condition above.

## 2. A shape criterion valid without the short-period hypothesis

Let $D=\sqrt{J/W}$. By (2),
$$
 (WJ)^{\boldsymbol{\cdot}}=(3-2L)J-4KW ,
 \qquad \langle4KW\rangle=(3-2r)\langle J\rangle .
$$
Hölder applied to $(4KJ)^{1/3}=D^{2/3}(4KW)^{1/3}$ gives
$$
 C[p]^2=\frac{\langle D\rangle^2}{M^2}
 \ge \frac{\mathcal S}{r^2(3-2r)},\qquad
 \mathcal S=\frac{\langle LJ\rangle^2\langle(4KJ)^{1/3}\rangle^3}
                  {M^2\langle J\rangle^3}.                          \tag{3}
$$
Here $0<r<3/2$ and $1-r^2(3-2r)=(1-r)^2(1+2r)$. Thus $\mathcal S\ge1$ suffices. This criterion only involves the geometric quantities, with no integration of the energy equation.

There is a family of alternative bounds for unrestricted periods. Let $A=L-J$, take a positive $C^1$ function $\Psi$ on its range, and put
$$
 \gamma=J(\log\Psi)'(A),\qquad K_*=4K(1-\gamma)+\gamma L^2.
$$
Whenever $K_*\ge0$, one has
$$
 C[p]^2\ge\frac{\langle(K_*J\Psi(A))^{1/3}\rangle^3}
 {M^2\langle(3-2L)J\Psi(A)\rangle}.
$$
Indeed $\dot A=4K-L^2$ and averaging the derivative of $WJ\Psi(A)$ gives the same Hölder argument. For example, $\Psi(a)=\exp(ta)$ works for every $0\le t\le1/\max J$. The rest of this proof uses only the constant weight.

Normalize $L,J,K,K_2$ by dividing by $\bar L,\bar L,\bar L^2,\bar L^3$ respectively, where $\bar L=\langle L\rangle$ before normalization. Multiply $z$ by $\bar L$ and replace $p$ in the first three equations of (2) by $\bar L^2 p$. The resulting equations have the same form, the period becomes $T$, $\mathcal S$ is unchanged, and $\langle L\rangle=1$. We use these normalized quantities in §§3–5. In particular $M=1+m_2$ in these sections. No assumption on the rescaled minimum of $p$ is needed.

## 3. The profile in a moving coordinate

Let $h=L-1$. From $(1/L)^{\boldsymbol{\cdot}}\le1$ and periodicity, the oscillation of $1/L$ is at most $T$. Since $\langle L\rangle=1$, for $T\le10^{-3}$ we have $0.999\le L\le1.002$. Moreover $|h|\le0.51 T$. Indeed $\dot L\ge-(1.002)^2$, and comparison at each point with the forward and backward averages over a period gives $|h|\le(1.002)^2 T/2$.

In unscaled variables take $w=L-v$ and $g(z,w)=U(x,y)^{-2}$ for $0<w\le L$. It is a valid coordinate since $\partial_y w=U^{-2}>0$. Under normalization also divide $w,v$ by $\bar L$, leaving $g$ unchanged. In either convention
$$
  J=\int_0^L g\,dw,\qquad K=\int_0^L(L-w)g\,dw,\qquad
  K_2=\int_0^L(L-w)^2 g\,dw .
$$
Since $\dot w=-w(2L-w)$ along a fixed past point, we have
$$
 g_z-w(2L-w)g_w=-2(L-w)g,\qquad g(z,L)=1.
$$
Subtract $g_0(w)=2w-w^2$, the equilibrium function at $L=1$. Then $e=g-g_0$ satisfies
$$
 e_z-w(2L-w)e_w=-2(L-w)e-2hw^2,\qquad e(z,L)=h^2 .
$$

For $N(z)=\int_0^L e^w|e(z,w)|\,dw$ (where $e^w$ denotes the exponential), integration by parts gives
$$
 \dot N\le
 -\int_0^L e^w[4(L-w)+w(2L-w)]|e|\,dw
 +2|h|\int_0^L e^w w^2\,dw+e^L h^2(\dot L+L^2).                   \tag{4}
$$
The absolute-value chain rule holds almost everywhere on every truncated interval $w\ge\epsilon>0$, since the characteristic formulas give local Lipschitz regularity there for the finite piecewise constant profile. The lower boundary term is nonpositive. Taking $\epsilon\downarrow0$ in the integrated inequality is justified by bounded $g$ and the integrable right-hand side. Equivalently (4) holds distributionally. The damping bracket is decreasing in $w$ on this interval and is at least $L^2\ge0.99$.

Put $B(h)=\int_0^h e^{1+t} t^2\,dt$. Then $|B|\le |h|^3$ and the term containing $\dot L$ in (4) is $\dot B$. Thus
$$
 (\partial_z+0.99)(N-B)\le1.86|h|.
$$
Indeed $2 e^{1.002}(1.002)^3/3+e^{1.002}(1.002)^2(0.00051)+0.99(0.00051)^2<1.86$. Convolving from the infinite past against the positive exponential kernel of mass $1/0.99$, or first mollifying the periodic inequality, gives
$$
 \|N\|_a\le2\|h\|_a,\qquad a=2,\infty .                            \tag{5}
$$
All $L^2$ norms use normalized period measure.

The values of $J,K,K_2$ computed with $g_0$ at $L=1$ are $2/3,1/4,2/15$. Consequently for either norm,
$$
 \|J-2/3\|_a,\quad\|K-1/4\|_a,\quad\|K_2-2/15\|_a
                          \ \le\ 3.1\|h\|_a.                       \tag{6}
$$
Indeed the error at fixed $L$ is at most $(1.002)^2 N$. The derivatives of $\int_0^L (L-w)^j g_0(w)\,dw$ for $j=0,1,2$ have magnitude at most $(1.002)^2$ since $0\le g_0\le1$ on this interval.

## 4. First-order variation with uniform errors

Write $\delta X=X-\langle X\rangle$ and use
$$
 A_0=J-L,\qquad
 A_1=K-\tfrac23 h-\tfrac12 h^2-h(J-L+1/3).
$$
These choices eliminate $\dot L$ from the derivatives. From (2),
$$
 \dot A_0=L^2-4K,\qquad
 \dot A_1=J L^2-5K_2-h\dot A_0 .
$$
By (6), $\|\dot A_0\|_a\le15\|h\|_a$ and $\|\dot A_1\|_a\le24\|h\|_a$. For example the second constant is bounded by $3.1(1.002)^2+(2/3)(2.002)+5(3.1)+15(0.00051)<24$.

Use the periodic Poincaré inequality $\|\delta X\|_2\le T\|\dot X\|_2/6$ (by Fourier series) and the direct averaging bound $\|\delta X\|_\infty\le T\|\dot X\|_\infty/2$. These give
$$
 \|\delta J-h\|_2\le 2.5 T\|h\|_2,\qquad
 \|\delta K-\tfrac23 h\|_2\le 6.4 T\|h\|_2.
$$
For the second bound, subtracting a mean is a contraction in $L^2$ and the last two product terms in $A_1$ cost at most $(0.5+3.1+1)(0.51)T\|h\|_2$. In the supremum norm the corresponding constants are $7.5$ and $17$, allowing a factor two for subtracting the mean of the products.

Let $u_*=\delta J/\langle J\rangle$ and $v_*=\delta K/\langle K\rangle$. Since $|\langle J\rangle-2/3|\le3.1(0.51)T$, $\langle J\rangle>0.66$ and $4\langle K\rangle=1+m_2$, the estimates imply
$$
 \|u_*-\tfrac32 h\|_2\le0.008\sqrt{m_2},\qquad
 \|v_*-\tfrac83 h\|_2\le0.026\sqrt{m_2},
 \qquad \|u_*\|_\infty\le1.53\|h\|_\infty,\quad
 \|v_*\|_\infty\le2.74\|h\|_\infty .                               \tag{7}
$$

## 5. Positivity of the shape criterion

Now
$$
 \mathcal S=\frac{(1+\langle h u_*\rangle)^2}{1+m_2}
 \left\langle[(1+u_*)(1+v_*)]^{1/3}\right\rangle^3 .
$$
The first correlation is at least $1.492m_2$. From (7),
$$
 \langle u_*^2+v_*^2-u_*v_*\rangle
 \le [1.51^2+2.70^2-4+0.008(2.70)+1.5(0.026)]m_2
 <5.64m_2.
$$
Expand $[(1+t u_*)(1+t v_*)]^{1/3}$ through degree two in $t$ at zero and evaluate at one. The linear term has mean zero and the quadratic term is $-(u_*^2+v_*^2-u_*v_*)/9$. The third derivative on $[0,1]$ has magnitude at most $\tfrac12(|u_*|+|v_*|)^3$ by the product rule since both absolute values are below $0.002$. Thus the mean absolute remainder is bounded by
$$
 \tfrac1{12}(1.53+2.74)(0.00051)(1.51+2.70)^2m_2<0.0033m_2.
$$
In particular the averaged cube root is at least $1-0.631m_2$. Since $0\le m_2\le(0.00051)^2$, we get
$$
 \mathcal S\ge
 \frac{(1+1.492m_2)^2(1-0.631m_2)^3}{1+m_2}
 \ge 1+0.07m_2.
$$
For the last inequality replace the two numerator factors by $1+2.984m_2$ and $1-1.893m_2$ and multiply. Combining with (3) proves (1) in the original scale. If $m_2=0$, (2) gives a constant gap and equality with one requires $r=1$, hence $p=1$.

[Exact checks of the constants](domino_check.py) use only rational arithmetic.
