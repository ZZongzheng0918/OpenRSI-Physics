# A global speed bound from geometric comparison and time averages

For [PC-91313](problem.json) use the original admissible profiles. Let
$$
  \langle f\rangle=\frac{\int_0^P pf\,dx}{\int_0^P p\,dx},\qquad
  M=\langle L^2\rangle,\qquad
  r=\frac{\langle LJ\rangle}{\langle J\rangle},\qquad
  \nu=\frac{3\langle LJ\rangle}{2M}.
$$

**Theorem.** For **all** periods, contrasts and numbers of layers,
$$
 C[p]^2 >
 \frac{\big[\nu(0.9614-0.0675r)+0.093r\big]^3}{\nu r^2(3-2r)},
 \qquad
 \frac{11(81-12r^2)}{12(81-14r^2)}\le\nu\le1 .                     \tag{1}
$$
The first bound increases with $\nu$ throughout this range. Consequently
$$
 C[p]>0.9315\quad\text{always},\qquad
 C[p]>1\quad\text{if } r\le0.735\ \text{or}\ r\ge1.17 .             \tag{2}
$$
For example, the second result applies if all gaps satisfy $p\ge (200/147)^2$ or if all gaps satisfy $4/9<p\le(100/117)^2$, by constant comparison. Only the two weighted means in (1) matter, so pointwise restrictions on the gaps are unnecessary. These estimates complement the [short-period](domino_short.md) and [near-equilibrium](domino6_uniform.md) results. They do not settle the whole intermediate range.

## 1. A sharp lower envelope for the second geometric moment

Use $U(x,y)$ and $v=\int_y^x U(x,\xi)^{-2}d\xi$ of [the evolution identities](domino_short.md), with $y\le x$. At fixed $x$ use $v$ as coordinate in $[0,L)$ and set $g(v)=U(x,y)^{-2}$. Then
$$
 J=\int_0^L g(v)\,dv,\qquad K=\int_0^L v g(v)\,dv .
$$
Write $k=2/3$ and $s=-U_y/U$. Comparison gives $s\ge k\tanh(k(x-y))\ge k^2v$. Indeed $s$ evolves as $s_t=p(x-t)-s^2$ in the backward distance $t=x-y$ with zero initial value, and $U\ge\cosh(kt)$ implies $v\le\tanh(kt)/k$.

For another bound set $f(x)=\exp(\int_0^x d\xi/L(\xi))$. From $L_x=1-pL^2$, $f''=pf$ and $f'/f=1/L$. The Wronskian of $f$ and $U(x,\cdot)$ equals $f(x)/L(x)$ in the convention $f'U-fU_y$. Integrating the derivative of $f/U$ from $-\infty$ gives
$$
 L(x)-v=\frac{L(x)f(y)}{f(x)U(x,y)},\qquad
 \frac{g(v)}{L(x)-v}=\frac1{L(y)}+s\ge k+s.
$$
Hence
$$
                 -2g/(L-v)+2k\le g'(v)=-2s\le-2k^2v .             \tag{3}
$$
The piecewise smooth equations hold through jumps in integral form. In particular $g(v)\le1-k^2v^2$, and
$(g(v)-2k(L-v))/(L-v)^2$ is nondecreasing.

For $0\le a<L$ put
$$
 g_a(v)=
 \begin{cases}
  1-k^2v^2,&0\le v\le a,\\
  2k(L-v)+c(L-v)^2,&a<v\le L,
 \end{cases}\qquad
 c=\frac{1-k^2 a^2-2k(L-a)}{(L-a)^2}.
$$
Use the first line alone at $a=L$. By (3), $g_0\le g\le g_L$. Therefore some $a$ gives $\int g_a=J$ by continuity of the integral. On $v\le a$ we have $g-g_a\le0$, and on $v>a$ the ratio $(g-g_a)/(L-v)^2$ is nondecreasing. Thus $g-g_a$ changes sign at most once from negative to positive. Equal mass implies
$$
                          K\ge K_a:=\int_0^L v g_a(v)\,dv,
$$
by subtracting a crossing coordinate from $v$ in the difference integral. The endpoint cases follow directly by pointwise comparison.

Define $\mu=kL$, $X=a/L$, $w=1-X$, $m=1-\mu^2 X^2$. Integration gives
$$
 j=3J/L=3X-\mu^2X^3+mw+\mu w^2=1+\mu+(1-\mu)(2X+\mu X^2),
$$
$$
 b=12K_a/L^2=6X^2-3\mu^2X^4+4X(mw+\mu w^2)+mw^2+2\mu w^3 .
$$
On the full unit square in $\mu,X$,
$$
       4\cdot60000^3 b j-81[j(19228-2025\mu)+5580\mu]^3>0 .        \tag{4}
$$
For an exact verification expand the polynomial in the tensor Bernstein basis of bidegree $(9,6)$. A monomial $\mu^iX^j$ has coefficient
$\binom{k_1}i\binom{k_2}j/(\binom9i\binom6j)$ at index $(k_1,k_2)$, taking an out-of-range binomial as zero. Bisect each coordinate once by repeated pair averaging of coefficients. The minimum of all four sets of coefficients is $6151267924240365/7168>0$ as checked in [the exact replay](domino7_check.py). Bernstein basis functions are nonnegative and sum to one.

Cubing both sides and using $K\ge K_a$ shows (4) gives
$$
 \left(\frac{16KJ}{9}\right)^{1/3}
             > 0.9614J-0.0675LJ+0.062L^2 .                         \tag{5}
$$
From the energy identity and Hölder in [§2](domino_short.md),
$$
 C[p]^2\ge\frac{\langle(4KJ)^{1/3}\rangle^3}
                 {M^2(3-2r)\langle J\rangle}.
$$
Insert (5) and $\langle J\rangle/M=2\nu/(3r)$ to get the first bound in (1).

## 2. A telescoping identity for the change of time

Set $\tau=\int_0^x d\xi/L(\xi)$ and write $A(\tau)=L(x)$, with $A'$ the $\tau$ derivative. Use $E$ for period averages in $\tau$ and $E_A H=E(AH)/EA$. Crucially
$$
 pL\,dx=(1-A'/A)d\tau,\qquad
 P=\int A\,d\tau,\qquad A'/A=1-pA^2 .
$$
The first weight cannot simply be replaced by $d\tau$.

For $y\ge0$ define
$$
 D(\tau,y)=\frac1{A(\tau)}
     \int_0^y A\!\left(\tau-\tfrac12\log(1+2v)\right)\,dv,\qquad
 I_n(\tau)=\int_0^\infty(1+D(\tau,y))^{-n}\,dy,\quad n\ge3 .
$$
The Wronskian in §1 also gives, with $d=\tau(x)-\tau(\xi)$ and $y=(e^{2d}-1)/2$,
$$
 U(x,\xi)=e^{-d}[1+D(\tau,y)] .
$$
In fact $(U/f)_\xi=-f(x)/(L(x)f(\xi)^2)$, so integration up to $x$ gives this formula after substitution. It follows that
$$
 \frac{J}{L}=\int_0^\infty (1+2y)(1+D)^{-4}D_y\,dy
            =\frac13+\frac23 I_3,\qquad
 \nu=\frac12+\frac{E[(A-A')I_3]}{EA}.                              \tag{6}
$$
Here integration by parts uses $D\ge c y$ for $c=\min A/\max A>0$.

Integrating the derivative of the time-shifted argument by parts gives
$$
 D_\tau=1+(2-A'/A)D-(1+2y)D_y .
$$
For every integer $n\ge3$ this yields
$$
 (A I_n)'= A[1+(2-2n)I_n+nI_{n+1}]
               +A'[(n+1)I_n-n I_{n+1}].
$$
All differentiations hold almost everywhere by Lipschitz regularity at fixed profile, with domination by a constant times $(1+cy)^{-n}$ for the differentiated integrands at fixed $n$.

Average and sum with coefficients $c_n=3/[n(n+1)]$. Since $(n+1)c_n=(n-1)c_{n-1}$ for $n\ge4$, the $A'$ terms reduce to $E[A'I_3]$. Using $\sum_{n\ge3}c_n=1$ and (6) gives
$$
                  \nu=\frac32-\sum_{n\ge4}(n-3)c_n E_A I_n .       \tag{7}
$$
The sums converge absolutely by $I_n\le 1/[c(n-1)]$. In particular the derivative term in (6) changes which way a Jensen bound goes.

For each $y$, $E_A D=y$ by translation invariance. Convexity gives $E_A I_n\ge1/(n-1)$. Conversely $A'/A\le1-k^2A^2$ yields
$$
 \frac{A(\tau-\ell)}{A(\tau)}
       \ge [\mu^2+(1-\mu^2)e^{2\ell}]^{-1/2},\qquad \mu=k A(\tau).
$$
For example integrate $(A^{-2}-k^2)'\ge-2(A^{-2}-k^2)$ backwards. Thus $D\ge u$, where $y=u+(1-\mu^2)u^2/2$. Substitution gives
$$
 I_n\le \int_0^\infty \frac{1+(1-\mu^2)u}{(1+u)^n}\,du
       =\frac1{n-1}+\frac{1-\mu^2}{(n-1)(n-2)} .
$$
The sums of $(n-3)c_n/(n-1)$ and $(n-3)c_n/[(n-1)(n-2)]$ over $n\ge4$ equal $1/2$ and $1/12$. To verify this put $m=n-3$ and telescope $F(m)-F(m+1)$ for $F(m)=3(m+1)/[(m+2)(m+3)]$ and $F(m)=(3m+1)/[2(m+1)(m+2)(m+3)]$ respectively. Hence (7) proves
$$
          \frac{11}{12}+\frac{\langle L^4\rangle}{27M}
              \le\nu\le1 ,                                        \tag{8}
$$
where $E_A A^2=\langle L^4\rangle/M$ since $\int A^2 A'\,d\tau=0$. The upper inequality is strict for a nonconstant profile, by strict Jensen for small $y>0$ where $D$ varies with phase. Indeed the second-order term in $D=y-(A'/A)y^2/2+o(y^2)$ detects different logarithmic derivatives at interior phases of the layers.

By (3), $J/L\le1-4L^2/27$. Jensen under the positive weight $J$ in the original bracket average gives
$$
 \frac{\langle L^4\rangle}{M}
 \ge\frac{\langle J\rangle}{M}
       \frac{r^3}{1-4r^2/27}
 =\frac{2\nu r^2}{3(1-4r^2/27)},
$$
using convexity of $s^3/(1-4s^2/27)$ on $0<s<3/2$ by its positive power series. Substituting in (8) gives the second bound in (1).

## 3. Scalar comparison and reproduction

The derivative in $\nu$ of the lower bound in (1) has the sign of $2\nu(0.9614-0.0675r)-0.093r$, positive for $\nu\ge11/12$ and $0<r<3/2$. Set $N=11(81-12r^2)$, $H=12(81-14r^2)$. To certify $C[p]>t$ it thus suffices to verify positivity of
$$
  [N(9614-675r)+930rH]^3-t^2\,10000^3NH^2r^2(3-2r).
$$
For $t=0.9315$ all Bernstein coefficients are positive after dividing $[0,3/2]$ into 64 equal subintervals. For $t=1$ they are positive on each of $[0,0.735]$ and $[1.17,1.5]$ without subdivision. This proves (2).

Run `python -I -B domino7_check.py` with standard Python for [the exact certificate output](domino7_check.txt). The script handles (4) and the final scalar checks using integer and rational arithmetic. The ODE, comparison and averaging arguments above require no numerical wave simulation.

The model and prior perturbative results are in [the proposal by Xinglang Zhang and Zhiqing Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/12102). This local calculation uses their setting and the earlier geometric energy reduction. During the derivation an attempted direct time average dropped the $A'$ term. Equations (6)–(8) retain it and show that the resulting tentative lower bound $\nu\ge1$ would be reversed. This is a sufficient-region result only.
