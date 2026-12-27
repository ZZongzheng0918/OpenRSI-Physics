# Splitting the slope products by angular frequency

Zongzheng Zhang, Tsinghua University  
Further comparison for [PC-90962](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605)

Use the notation of [the cylinder argument](shear-source.md), including
$k=\sqrt{\omega}$ and $d=P/(2\pi)-1$. The section is convex, of
area $\pi$, and is not a disk.

**Theorem.** The strict amplitude inequality $|Q_\Omega|<|Q_B|$
holds in each of the following cases.
$$
 \begin{array}{ll}
 d\le 0.0001 & \text{at every frequency},\\
 d\le 0.00025 & k\ge64,\\
 \omega\ge8000 & \text{without a shape restriction beyond convexity},\\
 p\text{-fold rotational symmetry},\quad p\ge17 & \text{at every frequency}.
 \end{array}                                                       \tag{E1}
$$
The same proof gives two sufficient conditions on a log radius $h$
with $h_1=h_{-1}=0$. The three bounds in each row are simultaneous.
All angular norms use normalized measure.
$$
\begin{array}{c|r|rrr}
 & k\ge & \|h\|_\infty\le H&\|h'\|_\infty\le\delta&\|h'\|_2\le\sigma\\ \hline
 \mathrm{I}&22 &0.019&0.163&0.017\\
 \mathrm{II}&64&0.032&0.226&0.0271
\end{array}                                                        \tag{E2}
$$
We use an exact exponential comparison of two disk modes, then
separate the two smallest nontrivial angular frequencies in each
product involving the slope. A separate estimate for the zero mode
keeps the area correction small. All bands allow arbitrary phases.

## 1. Disk estimates at the new cutoffs

We give details of the adjustments to §§1–3 of the cylinder proof.
Throughout $k\ge22$, (IB2) and its proof in
[the distance estimate](innerband.md) give
$|D_0-z+1/2|\le0.225/k$ and hence $|D_1-z+1/2|\le0.5/k$
by the same division as there. In particular $|D_0|\ge0.97k$,
$k I_0^*\le0.72$, $0.683\le R_1/k\le0.708$, and $k I_1^*\le0.71$.
The Wronskian estimate of the cylinder proof gives
$|D_n-\lambda_n|\le1.61$ starting with $k I_n^*\le1/\sqrt2+4/k$,
so $k I_n^*\le0.781$. Here the initial bound $4$ follows directly
from the exponential comparison below or from the Wronskian
against $E_n$ using $|V_n|\le1$ and $1-e^{-2t}\le2t$.
For $k\ge64$ we also have the old $1.56$ bound.

For $n\ge2$, $S_n\le S_1$ by the first identity in (Cyl6).
The series estimate on $S_1-I_1^*$ with $|D_1|\le1.02 k$ gives
$k S_1\le0.77$ here, $0.76$ above 28 and $0.73$ above 64.
By the Wronskian $|D_n-D_1|\le(n^2-1)S_1$. Thus
$$
 |A-1|\le(1+3S_1)/(k-0.51)\le0.053,\qquad
 |A/|A|-1|\le0.017\quad(k\ge64)
$$
where the second estimate uses $|A-1|<0.0164$ in that range
and the tangent to the circle about one.
With $x=n/k$ and $b_n$ from (Cyl3) this gives
$$
 b_n/k\ge0.998\max(x,\operatorname{Re}\lambda_n/k-1.61/k)-0.752 .
$$
For $x\le1.05$ we also have $b_n\ge0.26(n^2-1)/k$.
For $22\le k\le28$ the integer test of (Cyl3), now with
$N=160$ and last mode 30, gives
$\operatorname{Re}(A(D_n-D_1))>0.276(n^2-1)/k$ on 1,200
closed cells in $\omega$. Use $0.276/1.053>0.26$.
For larger $k$ use (Cyl3) itself. Consequently (Cyl4) still
holds, since for $x\ge1.05$ we have $b_n\ge0.2959 k$ and
$$
 |D_n-D_1|\le(b_n+0.053\cdot0.781 k)/0.998+0.781 k\le4b_n.
$$

Here are two refinements of the positive series estimates.
Shifting the same coefficients $c_j$ with $\alpha_j=n+2j$ as
in §1 of the cylinder proof gives, for $n\ge2$,
$$
 \begin{aligned}
 \|e^tV_n\|^2-I_n^*
 &=\sum_{j\ge1} c_j\frac{4\alpha_j(\alpha_j^2-n^2)}{k^4(\alpha_j-3)}\\
 &\le\frac4{k^4}\left(\frac{n^2+|D_n|^2}{2}+3R_n+36\right).
 \end{aligned}
$$
Indeed before shifting the multiplier is $1/(\alpha_j^2-1)$,
and afterwards $\alpha_j\ge4$. It follows that
$\sqrt k\|e^tV_n\|\le0.98$ for $x\le0.5$, using
$|D_n|/k\le1.016+1.61/k$. For $k\ge64$ we have the better
bound $0.92$ at every $x$. Up to $x=1$ use
$|D_n|/k\le1.19+1.56/k$ and $k I_n^*\le0.732$.
For $x>1$ use $|V_n|\le e^{-nt}$.
Similarly with $\chi=1-e^{-t}$, for $n=1$ one gets
$$
 k^3\|e^{-t}\chi V_1\|^2
 =\frac1k\sum_{j\ge1} c_j\frac{2(\alpha_j^2-1)}{2\alpha_j-1}
 \le(R_1+1/2)/k .
$$
Here the unshifted multiplier before scaling is
$2/((2\alpha_j+2)(2\alpha_j+3)(2\alpha_j+4))$.
Since $(R_1+1/2)/k\le1/\sqrt2+0.5/k^2$, we have
$k^{3/2}\|e^{-t}\chi V_1\|\le0.85$ for $k\ge22$. Also
$\sqrt k\|(\chi V_1)'\|\le\sqrt{0.71}<0.843$ by §3 there.

## 2. Approximating two modes together

Put $E_j=e^{-\lambda_j t}$ and $G_j=V_j-E_j$ for $j\ge1$.
Testing the equation for $G_j$ against its conjugate gives
$$
 \|G_j'\|^4+X^4\le
    \frac{k^2}{a_j(a_j^2-1)}X^2,\qquad
 X=k\|e^{-t}G_j\|,\quad a_j=\operatorname{Re}\lambda_j .
$$
Indeed the squared norm of $(e^t-e^{-t})E_j$ is
$1/(a_j(a_j^2-1))$. Thus $\sqrt k\|G_j'\|\le1.20$ and
$\sqrt k X\le1.69$ by $a_j\ge k/\sqrt2$.

For $k\ge64$, replacing $V_1 V_n$ by $E_1 E_n$ in
$k\int V_1 V_n$ costs at most
$1.69(0.92+0.86)/k<0.049$, by splitting off $G_1 V_n+E_1 G_n$
and using $\sqrt k\|e^t E_1\|\le0.86$. Multiplication of the
original integral by $A/|A|$ costs at most $0.017\cdot0.73$.
Write
$$
 a=1/\sqrt2,\quad r=0.708,\quad v=\sqrt{x^4+1},\quad
 b=\sqrt{(x^2+v)/2}.
$$
Then $a\le a_1/k\le r$, $a_n/k=b$, and
$\operatorname{Im}\lambda_j/k=k/(2a_j)$. By the Wronskian,
$$
 b_n/k\ge c(x)(x^2-k^{-2}),\qquad
 c(x)=\frac{a+b}{(r+b)^2+(a+1/(2b))^2}-0.062 .                    \tag{E3}
$$

Use the following four numbers for each nonzero absolute mode $n\ge2$.
$$
 (Y_n,U_n,Z_n,M_n)=
 \frac{1}{\sqrt{b_n}}\left(
 n\|V_n\|,\ \|W_n'\|,\ k\|e^{-t}W_n\|,\ k\sqrt{I_0^*}/|D_0|\right).
$$
Their upper bounds in cases I and II are
$$
\begin{array}{cl|rrrr}
 & \text{range} &Y_n&U_n&Z_n&M_n\\ \hline
 \mathrm{I}&2,3&2&1.07&1.12&1.01\\
 &n\ge4&1.79&0.97&1.15&0.46\\[2pt]
 \mathrm{II}&2,3&1.84&0.94&0.96&0.94\\
 &n\ge4,\ x\le0.325&1.64&0.50&0.66&0.42\\
 &0.325\le x\le0.8&1.61&0.595&0.65&0.09\\
 &0.8\le x\le1.2&1.42&0.62&0.62&0.04\\
 &1.2\le x\le3&1.10&0.68&0.59&0.04\\
 &x\ge3&0.84&0.78&0.80&0.02
\end{array}                                                        \tag{E4}
$$
At shared endpoints use the first applicable row.
For the zero mode take $b_0=1/k$ as a weight only. The bounds
are $(0,1.76,1.76,0.88)$ and $(0,1.74,1.74,0.87)$ by (Cyl7)
with the respective estimates on $|D_0|$.

We detail the verification. For $x\le0.5$ in case I put
$\rho=\sqrt{n^2-1}$. Test $L_1(V_1-V_n)=\rho^2 V_n$ as in (Cyl6),
using the improved bound for $\|e^t V_n\|$. Thus
$$
 (U_n,Z_n)\le
 \frac1{\sqrt{0.26}}\left[\frac{(0.843,0.85)}\rho+
              (0.694,0.98)\frac\rho k\right] .
$$
Check $n=2,3$ separately. For $n\ge4$ check the endpoints
$\sqrt{15},11$ by convexity with $k\ge22$, and for $\rho\ge11$
use $\rho/k\le0.5$. In case II for $x\le0.325$ use $c(x)>0.29$
from (E3) and the same formula replacing $0.26,0.694,0.98$
by $0.29,0.651,0.92$, respectively. Now use $k\ge64$
and the endpoint $20.8$ instead of 11. For $Y_n,M_n$ use
$S_n\le S_1$ and §1. This also proves the case I bounds on
$Y_n,M_n$ through $x=1.05$. Beyond that use $S_n\le1/(2n)$
and the linear bound for $b_n$.

For the intermediate cells let $K$ be the lower bound on $k$.
In case I let $L$ be the maximum of
$0.998\max(x,b-1.61/K)-0.752$ and, only when $x\le1.05$,
$0.26(x^2-1/K^2)$. In case II let
$$
 L=\max\{0.999\max(x,b-1.56/K)-0.722,\ c(x)(x^2-1/K^2)\}.
$$
In the latter use the sharper phase bound of §1,
$k I_n^*\le0.732$ and $c(x)>0$ through $x=6$.
In both cases $b_n/k\ge L$. For case II use
$Y_n\le x\sqrt{\min(0.73,1/(2x))/L}$ and $M_n\le0.87/(K\sqrt L)$.

The two exponentials can be subtracted before estimation. Put
$p=\lambda_1$, $q=\lambda_n$, $u=\operatorname{Re}p$ and
$w=\operatorname{Re}q$ temporarily. Direct integration gives
$$
 \|E_1-E_n\|^2=\frac{|p-q|^2(u+w)}{2uw|p+\bar q|^2},\qquad
 \frac{\|E_1'-E_n'\|^2}{\|E_1-E_n\|^2}=
 \frac{u|q|^2+w|p|^2}{u+w}.
$$
Use $|p-q|=(n^2-1)/|p+q|$, $|p+\bar q|\ge u+w$ and §2.
Then $k\|E_1-E_n\|/\sqrt{b_n}\le T_*$ where
$$
 T_*=\frac{x^2}{
 \sqrt{((a+b)^2+(1/(2r)+1/(2b))^2)\,2ab(a+b)L}} .
$$
By $W_n=E_1-E_n+G_1-G_n-\chi V_1$ it follows that
$$
 U_n\le T_*\sqrt{\frac{rv+1.001b}{a+b}}+\frac{3.25}{K\sqrt L},
 \qquad Z_n\le T_*+\frac{4.23}{K\sqrt L}.                         \tag{E5}
$$
Use $K=22$ on $[0.5,6]$ and $K=64$ on $[0.325,6]$ in the
respective cases. In addition at $K=28$, using case I on $[0.5,6]$
gives $U_n\le0.85$, $Z_n\le1.07$. These statements use closed
intervals of width $0.001$ in $x$, as detailed below.

For $x\ge6$ one can use the integration by parts in §3 of the
cylinder proof. Here $R_n/k\le x+0.075$ since
$1.61/22+1/(8\cdot6^3)<0.075$. Thus
$$
 \begin{aligned}
 \|V_1'-V_n'\|^2/k &\le x/2+0.113-0.683+2.01/x\\
                  &\le0.53(0.998x-0.752).
 \end{aligned}
$$
The last bound follows at 6 and then by differentiation.
Adding $0.843/(22\sqrt{0.998\cdot6-0.752})$ to $\sqrt{0.53}$
gives $U_n<0.78$. Similarly
$Z_n\le(\sqrt{0.71}+\sqrt{0.781}+0.85/22)/\sqrt{0.998\cdot6-0.752}<0.80$.
This completes (E4).

## 3. An estimate for arbitrary mixtures

Use the trial and residual of §§4–5 of the cylinder proof.
Let $Y,U,Z,M$ denote respectively the norms of $B,w_t,k e^{-t}w$
and $k e^{-t}h y_0$, all divided by $T=|D_0|\sqrt{\mathcal B}$.
Let $Y_*,U_*$ denote the corresponding norms of $h'B,h'w_t$
divided by $T$. Use
$$
 g=2H e^{2H},\qquad K_*=\sqrt2/(1-\delta).
$$
Then the total error relative to (Cyl9), divided by $T^2$, is at most
$$
 \begin{aligned}
 &2YU_*+U_*^2+g(Z^2+2MZ)\\
 &\qquad +K_*\left[(Y_*+\delta U_*)^2+U_*^2+g^2(Z+M)^2\right].
 \end{aligned}                                                    \tag{E6}
$$
Here $e^{-2H}>1-\delta$ in (E2). The first line bounds the trial
terms and the second bounds the stationary correction, with the
two products still inside their norms.

Put $\beta_m=b_{|m|}|h_m|^2/\mathcal B$ for $|m|\ge2$ and
$\beta_0=|h_0|^2/(k\mathcal B)$. The nonconstant weights sum to one.
By area and (Cyl4),
$$
 \beta_0\le\frac{e^{4H}H^2}{0.78(1-e^{4H}H^2)}
 \le0.0009,\ 0.0015\quad\text{in I, II respectively}.
$$
By Parseval, $Y^2\le\sum\beta_m Y_{|m|}^2$, and similarly for
$U,Z,M$. Split the indices into the low group $|m|=2,3$, the
high group $|m|\ge4$, and the mean. A function $f$ of $t,\theta$
with only those four low frequencies satisfies
$\|h'f\|_2\le2\sigma\|f\|_2$ by Cauchy–Schwarz in its four
coefficients. On the mean use $\sigma$ and on the high group
use $\delta$.

For positive $u_*,v_*,t_*$ define triples in the order low, high,
mean by
$$
 \begin{aligned}
 m_*&=(4\sigma^2(1+1/v_*),\ (1+v_*)\delta^2,\ 0),\\
 n_*&=(4\sigma^2(1+1/u_*)(1+t_*),\ (1+u_*)\delta^2,\
                  \sigma^2(1+1/u_*)(1+1/t_*)).
 \end{aligned}
$$
It follows that $Y_*^2\le\sum\beta_m m_*[m]Y_{|m|}^2$,
$U_*^2\le\sum\beta_m n_*[m]U_{|m|}^2$, where brackets select
the group. Indeed apply the triangle inequality, separate high
from low plus mean by Young's inequality, and then separate
low from mean for $U_*$. There is no mean in $B$.

Choose positive $a_*,b_*,c_*$ and define
$$
 \begin{aligned}
 A_*&=1+1/a_*+K_*(1+(1+1/b_*)\delta^2),\qquad
 B_*=K_*(1+b_*),\\
 C_*&=(g+K_*g^2)(1+c_*),\qquad
 D_*=(g+K_*g^2)/c_*+K_*g^2.
 \end{aligned}
$$
Apply Young's inequality to the three cross terms in (E6).
The resulting bound is the sum with weights $\beta_m$ of
$$
 (a_*+B_* m_*[m])Y_{|m|}^2+A_* n_*[m]U_{|m|}^2+
                     C_* Z_{|m|}^2+D_* M_{|m|}^2 .
$$
Use the following values, in thousandths.
$$
\begin{array}{c|rrrrrr|r}
 &a_*&b_*&c_*&u_*&v_*&t_*&\text{total bound}\\ \hline
 \mathrm{I}&92&110&500&90&75&80&960\\
 \mathrm{II}&85&90&800&220&140&70&940
\end{array}
$$
For the last column take the maximum over nonconstant rows of
(E4), then add the mean cost multiplied by its weight bound.
This proves the required bound even for infinitely many modes.

In (Cyl9) the constant mode costs at most $0.725\beta_0<0.002$
relative to $\mathcal B$. Thus the lower bound on the real part
of $(1-Q_\Omega/Q_B)/(2|A|)$ is $0.038\mathcal B$ in both cases,
while its absolute value is at most $5\mathcal B$ by (Cyl4).
Since $\mathcal B\le0.8\delta^2/k$ and
$25\cdot1.053\cdot0.8\delta^2/k<0.038$ in each row,
the modulus argument of §5 of the cylinder proof proves (E2).

## 4. Perimeter, symmetry and the global cutoff

For $d\le0.0001$ and $d\le0.00025$ respectively, use §6 of
the cylinder proof with a centering radius $12d$. The respective
bounds for $\epsilon$ there are $0.01743$ and $0.02765$, with
$\epsilon^2\le3.06d$ in both cases. Thus the initial gradient
is at most $8.4\pi d$ and the Lipschitz constant of the difference
of gradients is at most $0.244\pi$, by
$8\epsilon/(1-\epsilon-12d)^3<0.244$.
Since $8.4+12\cdot0.244<12$, the center exists.
In the support derivative estimate substitute first $v\le1+\epsilon$
and then $v\le0.225$ in both cases, obtaining $v\le0.158,0.215$
respectively. The log radius and slope bounds in (E2) follow from
$-\log(1-\epsilon-12d)$ and $(v+12d)/(1-\epsilon-12d)$.

Put $m=1-\epsilon-12d$ and $M=2-m$ here. For $R=e^h$,
$$
 1-\langle R\rangle=\frac{\operatorname{Var}(R)}{1+\langle R\rangle}
 \le\frac{M^2}{4(1+m)}\langle h'^2\rangle .
$$
Indeed use two independent angular points and the Lipschitz
bound for the exponential to compare the variances, then the
absence of first harmonics of $h$. The perimeter identity now gives
$$
 d\ge\left(\frac m{1+\sqrt{1+\delta^2}}-
                 \frac{M^2}{4(1+m)}\right)\langle h'^2\rangle .
$$
This proves the two bounds on $\sigma$ in (E2). For $k\le22$
and $d\le0.0001$, use $\omega d\le0.0484<0.05$ in (G5)
of [the gap comparison](gapbounds.md). For $\omega\ge8000$
we have $k\ge64$, and if $d>0.00025$ then $\omega d>2$.
Use the $K=64$ row of [the two-point theorem](outer2.md).

Finally suppose there is $p$-fold symmetry with integer $p\ge17$.
For $k\le28$ use (G4) of the gap comparison at degree 17.
For $k\ge28$ use the center of rotation. If the largest radius
is $R_*$ then the closure contains the regular polygon on the
orbit of one such point, hence also the disk of radius
$R_*\cos(\pi/p)$. By area $1\le R_*\le\sec(\pi/p)$.
The angle between any supporting normal and the radius at
contact is at most $\pi/p$. Consequently
$$
 \|h\|_\infty\le-\log\cos(\pi/17)<0.018,\qquad
 \|h'\|_\infty\le\tan(\pi/17)<0.188 .
$$
All nonconstant modes have $n\ge17$. The case I estimates
with $K=28$ give $(Y_n,U_n,Z_n,M_n)\le(1.714,0.85,1.07,0.101)$.
Indeed when $x\le1.05$ use $k S_1\le0.76$ and (Cyl3) for
$Y_n,M_n$. Above this range use $S_n\le1/(2n)$ and the linear
bound. For $x\le0.5$ the small-mode formula in §2 uses
$\rho\ge\sqrt{288}$ and $\rho/k\le0.5$. Above this range
use (E5) and the tail estimate.
Here $k b_n\ge0.26\cdot288$, so $\beta_0<0.000005$ by area.
Including the mean gives
$(Y,U,Z,M)\le(1.715,0.851,1.071,0.102)$.
Use $Y_*\le0.188Y$, $U_*\le0.188 U$ directly in (E6)
with $H=0.018$ and $\delta=0.188$. The result is below $0.90$,
and $25\cdot1.053\cdot0.8\delta^2/28<0.098$.
This proves the symmetry assertion.

## 5. Reproduction

Run with assertions enabled and python-flint 0.9.0.

    python -I -B verify_bands.py
    python -I -B verify_extension.py

The [first verifier](verify_bands.py) checks case II, including
(E3) on 325 cells and (E4) via (E5) on the next 5,675.
The [second](verify_extension.py) uses
[the integer recurrence](verify_hessian.py) on $22\le k\le28$,
then checks the case I bounds from (E5) for $K=22,28$.
All real intervals use Arb at 128 bits with a ball enclosing
$[i/1000,(i+1)/1000]$, taking lower endpoints for the candidates
in the maximum defining $L$. At $x=1.05$ the adjacent right
cell uses just the linear and square-root bounds. Both scripts
check the summed costs including the mean, as reported in the
[case II](verify_bands-output.txt) and [case I](verify_extension-output.txt)
records. The analytic estimates cover the infinite tail and justify
the passage from the scalar tests to the original Dirichlet problem.
