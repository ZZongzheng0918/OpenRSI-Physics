# A global lower bound by two geometric envelopes and a weighted energy

For every admissible profile in [PC-91313](problem.json), with $E_x$ denoting the unweighted mean over a physical period,
$$
           C[p] > 0.9953,\qquad
           C[p] > 0.9822 + 0.15 E_x (L-1)^2.                    \tag{1}
$$
We also have
$$
 C[p]>0.9925-0.15(E_xL-1),\qquad
 C[p]>0.98488+0.175(E_xL-1).                                      \tag{1a}
$$
In particular $C[p]>1$ whenever $E_xL\le0.95$ or $E_xL\ge1.0864$.

Thus no spacing pattern can improve the normalized speed by a factor as large as $10000/9953$. The second bound proves strict comparison with the best uniform arrangement if $E_x(L-1)^2\ge89/750$. There are no restrictions on period, number of layers or contrast besides those of the question. This does not prove $C[p]\ge1$ everywhere.

## 1. Geometric envelopes on both sides

Use the exact variables in [the short-period proof, §1](domino_short.md) at the original scale, without imposing its period condition. Write $k=2/3$, $\mu=kL$, $j=J/L$, $b=4K/L^2$. With $v=\int_y^x U(x,\xi)^{-2}d\xi$ and $g=U(x,y)^{-2}$ at fixed $x$,
$$
 J=\int_0^L g(v)\,dv,\qquad K=\int_0^L v g(v)\,dv.
$$
At fixed $0<\mu<1$, the allowed $j$ lie between $(1+\mu)/3$ and $1-\mu^2/3$. The following two parametrizations, each for $0\le t\le1$, independently cover this whole interval of $j$, bounding $b$ from below and above at matching $j$.

* The lower envelope uses $w=1-t$ and $m=1-\mu^2t^2$. It is
$$
  3j=1+\mu+(1-\mu)(2t+\mu t^2),\qquad
  3b_-=6t^2-3\mu^2t^4+4t(mw+\mu w^2)+mw^2+2\mu w^3.
$$
Indeed the single-crossing argument in [the global comparison, §1](domino7_global.md) compares $g$ with the upper parabola $1-k^2v^2$ up to $v=tL$ and a matching tail $2k(L-v)+c(L-v)^2$ beyond. It shows that at the same mass this model has no larger first moment than $g$.

* For the new upper envelope put $a=(1-\mu)(1-t)$. Then
$$
             3j=3-3a+a^2-\mu^2,\qquad
             3b_+=6-8a+3a^2-3\mu^2 .
$$
To see this, let $G(v)=\sqrt{g(v)}$ and $H(v)=\sqrt{(1-av/L)^2-k^2v^2}$. Both are positive on $[0,L)$ and equal to one at zero. The derivative $dv/dy=-g$ gives $G_v=U_y$ and
$$
              G_{vv}=-p(y)G^{-3}\le-k^2G^{-3},\qquad
              H_{vv}=-k^2H^{-3}.
$$
At a jump of $p$, $G_v$ is continuous and the equations hold almost everywhere on compact subintervals. Wherever $G-H<0$ its second derivative is nonpositive, since $r\mapsto-k^2r^{-3}$ is increasing. Hence no connected component of this negative region can have two zero endpoints. In particular $G-H$ cannot become negative and then positive. Choose $a$ so that $\int H^2=J$, possible by the stated formula for $3j$ and the endpoints. Then $g-H^2$ has zero integral and at most one sign change from positive to negative. Subtracting a crossing coordinate in the first moment yields $K\le\int_0^L v H^2\,dv$. The formulas follow by integration and include the possibility of coincident profiles.

## 2. Storage avoiding derivatives of the gap

Use $z=\int_0^x p(\xi)d\xi$ and let a dot indicate its derivative. Define
$$
          A=L-J,\qquad Y=WJ,\qquad D=\sqrt{J/W}.
$$
The exact evolution equations yield
$$
    \dot A=4K-L^2,\qquad
    \dot Y=(3-2L)J-4K\,Y/J,\qquad
    Y/J=J/D^2.
$$
A function $V=f(A)+(3/4)\psi(A)Y$ therefore satisfies
$$
 D-\dot V=D+\frac{3J L^2}{4 D^2}\,G_*-
       \frac34(3-2L)J\psi(A)-f'(A)L^2(b-1),\qquad
 G_*=\psi(A)b-J\psi'(A)(b-1).
$$
This additive derivative has zero integral in $z$. It permits fitting the coefficient of the energy at different geometric states. If $G_*>0$, minimizing over all positive $D$ gives
$$
 \frac{D-\dot V}{L}\ \ge\
 \frac32\left(\frac32 jG_*\right)^{1/3}
 -\frac34(3-2L)j\psi(A)-f'(A)L(b-1).                          \tag{2}
$$
At fixed $j,L$ the effective weight $G_*$ is affine in $b$. Once its positivity is verified at both envelopes, the right-hand side of (2) is concave in $b$. Its minimum on $[b_-,b_+]$ is attained at an endpoint. This uses neither a sign assumption on $\psi'$ nor one on $4K-L^2$.

We certify a strict lower bound $L\,T(L)$ on (2). Integrating in $z$ and using
$$
 \int D\,dz=P C[p],\qquad
 \int L^2 T(L)\,dz=\int_0^P T(L(x))\,dx
$$
proves $C[p]>E_xT(L)$. The second equality follows from $\dot L=1/p-L^2$ and the zero integral of $\dot L T(L)$ over a period.

## 3. Exact certificate

In all rows take $Q=10^6$, $X=3A-1$ and the polynomials
$$
 \psi(A)=Q^{-1}\sum_{i=0}^3 c_i X^i,\qquad
 f'(A)=Q^{-1}\sum_{i=0}^3 d_i X^i.
$$
Any antiderivative gives the same comparison. The target is
$T(L)=(t_0+t_1(L-1)+t_2(L-1)^2)/Q$.

| $(t_0,t_1,t_2)$ | $(c_0,c_1,c_2,c_3)$ | $(d_0,d_1,d_2,d_3)$ |
|---|---|---|
| $(995300,0,0)$ | $(987472,36570,-220,29950)$ | $(447157,74487,-58144,109909)$ |
| $(982200,0,150000)$ | $(992917,118729,38411,-3603)$ | $(362752,-49887,31509,32186)$ |
| $(992500,-150000,0)$ | $(859341,40021,-26609,246289)$ | $(459225,216814,-1113073,545220)$ |
| $(984880,175000,0)$ | $(1154502,176317,-23451,11925)$ | $(306430,109360,-3217,82065)$ |

For either envelope set $J_3=3j$, $B_3=3b$, $K_0=8Q$ and $u=\mu$. In the integer program these two polynomial variables $J_3,B_3$ are named j,b. Since $L=3u/2$,
$$
  2X=3u(3-J_3)-2.
$$
Set $H=K_0\psi$, $H_p=K_0\psi'$, $F=K_0f'$ and
$$
 B_*=2HB_3-J_3uH_p(B_3-3),\qquad
 Z_*=6u K_0 T(L)+3(1-u)J_3 H+2uF(B_3-3).
$$
All are integer polynomials in $u,t$. Here $G_*=B_* /(6K_0)$, and $Z_* /(4K_0)$ is $LT(L)$ plus the two subtracted terms of (2) with signs reversed. The claimed positivity and strict comparison therefore follow by proving
$$
              B_*>0,\qquad 18K_0^2 J_3 B_*-Z_*^3>0
$$
on the whole unit square. Cubing preserves strict order even when $Z_*<0$.

The [integer verifier](domino9_check.py) converts each polynomial to the tensor Bernstein basis of its actual bidegree $(m,n)$. The coefficient at $(r,s)$ of the monomial $u^i t^j$ equals
$$
 \frac{\binom ri\binom sj}{\binom mi\binom nj}
$$
with out-of-range binomial coefficients zero. The initial conversion is scaled by $m!n!$. On an unresolved patch the program bisects one variable and transposes to alternate variables. This is the de Casteljau midpoint rule with a positive common scale of $2^d$ for degree $d$, implemented by pair sums and shifts. The algorithm accepts a patch only if every coefficient is strictly positive. All four corners must also be positive before subdivision. The depth guard raises an exception if exceeded. Every leaf therefore certifies strict positivity on its whole closed patch, since the basis functions are nonnegative and sum to one.

Run python -I -B domino9_check.py with standard Python 3.9 or later. The [output](domino9_check.txt) reports the degrees, number of certified leaves and maximum depth. Each new inequality only uses two low-dimensional polynomials per envelope, after the analytic reduction. The auxiliary search scripts did not enter the proof.

## 4. Why the pointwise method stops below one

The following limitation applies even to a nonlinear differentiable storage $V(A,Y)$. Suppose one tries to prove $D-\dot V\ge c L^2$ pointwise, allowing $0<L<3/2$, all the envelope data in §1 and arbitrary $Y>0$ with $D=J/\sqrt Y$. Then necessarily $c<0.9954$. Thus the first bound of (1) is within $10^{-4}$ of the best possible under exactly this relaxation.

Take
$$
 A=0.3301,\qquad L_1=0.8132,\qquad L_2=1.239,\qquad J_i=L_i-A.
$$
At $L_1$ take the lower envelope with $j=J_1/L_1$, and at $L_2$ take the upper envelope with $j=J_2/L_2$. Their respective parameters $t$ lie strictly between $0.24580063$ and $0.24580064$, and between $0.77287466$ and $0.77287467$. Set $B_i=b_i L_i^2$, $r=B_2-L_2^2>0$, $s=L_1^2-B_1>0$. Use the same energy state in the two evaluations,
$$
      Y=\frac{r(3-2L_1)J_1+s(3-2L_2)J_2}{r B_1/J_1+s B_2/J_2}>0.
$$
By construction $r\dot A_1+s\dot A_2=r\dot Y_1+s\dot Y_2=0$. The two gradients of $V$ are the same. Adding the two proposed inequalities with these positive weights thus forces
$$
        c\le \frac{rJ_1+sJ_2}{\sqrt{Y}(rL_1^2+sL_2^2)}<0.9954 .
$$
The barrier function in the verifier checks both brackets and the last strict inequality by rational arithmetic. For the lower envelope it bounds the positive factors and the negative term separately. For the upper one $6-8a+3a^2-3\mu^2$ is decreasing in $a$ throughout $[0,1]$.

These are two independent states of the relaxed pointwise test. They need not lie on the same admissible evolution, and this obstruction supplies no counterexample to the wave conjecture. Going beyond this relaxation requires some additional constraint, for example a correlation between energy and past geometry or dependence on a further geometric moment.

## Research record

The first attempt used a quadratic correction on the independent geometric and energy perturbations. The associated relaxed quadratic form retained a negative direction. The successful comparison keeps $Y$ linear in the storage while letting its coefficient depend on $L-J$. Eliminating $D$ then leaves a function concave in the remaining moment $K$. The lower envelope was available from the preceding global bound. The square-root comparison supplies the other endpoint. Fitting cubic coefficients by a grid of cutting planes is only a search method, since grid minima can miss failures between nodes. The final certificates cover the continuous domain directly.
