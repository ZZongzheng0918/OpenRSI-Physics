# A comparison through frequency 29/4 by conformal transplantation

Zongzheng Zhang, Tsinghua University  
Supplement to the research note for [Physics Commons PC-90962](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90962)

**Theorem.** Let $\Omega$ be a bounded open convex planar set of area $\pi$.
Write $s=i\omega$ and $Q_\Omega=\int_\Omega u$ where $(-\Delta+s)u=1$
with zero Dirichlet data. For the unit disk $B$,
$$
 |Q_\Omega|<|Q_B|\qquad (0\le\omega\le 29/4)
$$
unless $\Omega$ is a translate of $B$. This extends the low-frequency range
$\omega\le11/4$ in the problem statement. The proof includes a finite
ball-arithmetic certificate in §6. It is independent of the small-deformation
theorem in the main note.

The proof uses two different real variational inequalities. A real resolvent
at a positive shift bounds the phase of a hypothetical challenger. An
unshifted Dirichlet norm controls a quadratic remainder after the problem is
pulled back to the disk. A coefficient estimate for the conformal derivative
lets us use this second bound globally over the remaining shapes.

## 1. Normalization and a resolvent identity

Choose a Riemann map $F:B\to\Omega$ with $F(0)$ a point of maximum conformal
radius, with the argument of the disk variable chosen so that
$$
 F(\zeta)=a_0+a_1\zeta+G(\zeta),\qquad a_1>0,\qquad
 G(\zeta)=\sum_{n\ge3}a_n\zeta^n .
$$
Indeed the conformal radius at $F(\zeta)$ is
$(1-|\zeta|^2)|F'(\zeta)|$. For a convex domain this radius is at most
twice the distance to the boundary, by comparison with a supporting
half-plane. Thus the maximum is attained in the interior. Differentiating
at zero gives $F''(0)=0$. The radius is monotone under inclusion by the
Schwarz lemma, so $a_1$ is at least the inradius. By area change of variables,
$$
 p_n=n|a_n|^2,\qquad
 \mu=\sum_{n\ge3}p_n=1-a_1^2,\qquad
 \nu=\sum_{n\ge3}\frac{p_n}{n},\qquad
 0\le\nu\le\mu/3 .
$$
The case $\mu=0$ is the disk, so assume $0<\mu<1$.

Put $D=-\Delta$ on $B$ with Dirichlet data. Use the normalized integral
$[f]=\pi^{-1}\int_B f$, with bilinear pairing $[fg]$ for complex functions.
For real $f$ write $E(f)=[fD^{-1}f]$. With $\rho=|F'|^2$ set
$$
 H=\rho-1=a_1 U+R-\mu,\qquad U=2\operatorname{Re}G',\qquad R=|G'|^2 .
$$
Dirichlet energy is conformally invariant. In particular the pullback
$u\circ F$ lies in $H^1_0(B)$ and solves $(D+s\rho)(u\circ F)=\rho$.
These statements follow first for compactly supported tests and then by
density, using $[\rho |f|^2]\le\lambda_1(\Omega)^{-1}[|\nabla f|^2]$.
The same inequality and Cauchy--Schwarz show that $WH$ with bounded $W$
defines a continuous functional on $H^1_0(B)$, since $[\rho]=1$.
Write
$$
 v=1-su_B=\frac{I_0(z|\zeta|)}{I_0(z)},\qquad z^2=s,\qquad
 w=u\circ F-u_B .
$$
Then $(D+s\rho)w=vH$. Testing this equation against $u\circ F$ gives
$$
 \frac{Q_\Omega-Q_B}{\pi}
 =\left[H\frac{1-v^2}{s}\right]+[vHw].                       \tag{C1}
$$
At zero use $(1-v^2)/s=2u_B$. For a real angle $\theta$ put
$$
 X+iY=e^{i\theta/2}w,\qquad W+iV=e^{i\theta/2}v .
$$
The real and imaginary equations give
$$
 \operatorname{Re}\big(e^{i\theta}[vHw]\big)
 =2[WHX]-[|\nabla X|^2+|\nabla Y|^2]\le E(WH).             \tag{C2}
$$
This is an equality at $\omega=\theta=0$.

## 2. An estimate of the Dirichlet norm

Use $t=|\zeta|^2$, so that the normalized radial integral is $\int_0^1dt$.
For a radial real $W$ with $0\le W\le\sqrt c$ define
$$
 \begin{aligned}
 A_n&=\frac n2\int_0^1 t^{-n}
       \left(\int_0^t b^{n-1}W(b)\,db\right)^2dt,\\
 C_n&=\frac n4\int_0^1 t^{-1}
       \left(\int_0^t W(b)\,db\right)
       \left(\int_0^t b^{n-1}W(b)\,db\right)dt,\qquad
 B_0=C_1 .
 \end{aligned}                                               \tag{C3}
$$
The following estimate retains the effect of the missing quadratic
coefficient of $F$.
$$
\begin{aligned}
 E(WH)\le{}&(1-\mu)\sum_{n\ge3} p_n A_n
 +\mu^2 B_0-2\mu\sum_{n\ge3}p_n C_n\\
 &+c\left(\frac{\mu^2}{8}-\frac{3\nu^2}{4}
         +\frac{\sqrt{1-\mu}}2\,\nu\sqrt{\mu-3\nu}\right).
\end{aligned}                                                 \tag{C4}
$$

To prove it, start with polynomial $G$. The disk Green operator on an
angular mode $\ell$ has nonnegative radial kernel. With measure $r'\,dr'$
it is $\log(1/r_>)$ at $\ell=0$, and
$( (r_</r_>)^{|\ell|}-(r_<r_>)^{|\ell|})/(2|\ell|)$ otherwise,
where $r_<,r_>$ denote the smaller and larger radii. Orthogonality and
radial integration give $E(WU)=\sum p_n A_n$, $[WRD^{-1}W]=\sum p_n C_n$,
$E(W)=B_0$, and $[WU D^{-1}W]=0$.
For example, writing
$D^{-1}(\zeta^{n-1}W(t))=\zeta^{n-1}J_n(t)$ gives
$-4(t^n J_n')'=t^{n-1}W(t)$ and $J_n(1)=0$. Integrating this equation
and pairing with $t^{n-1}W(t)$ gives $A_n/(2n)$ for one complex mode,
before the two conjugate coefficients in $U$ are included.
The constant coefficient of $R$ on a circle is
$\sum n p_n t^{n-1}$.

The remaining terms are $E(WR)$ and $2a_1[WU D^{-1}(WR)]$.
By the nonnegative kernels, each is bounded above by $c$ times its
value at $W=1$ with each $a_n$ for $n\ge3$ replaced by $b_n=|a_n|$.
Indeed one expands by angular modes, takes absolute values of the
coefficients, then bounds each of the two radial weights by $\sqrt c$.
For these nonnegative coefficients the two unweighted expressions are
$$
 \frac18\sum_{m+n=p+q}\min(m,n,p,q)b_mb_nb_pb_q,
 \qquad
 \frac{a_1}2\sum_{m,n\ge3} b_m b_n b_{m+n-1}.                \tag{C5}
$$
All four indices in the first sum are at least three. To check the first
formula, the Green image of $\zeta^{n-1}\bar\zeta^{q-1}$ is
$$
 \frac{e^{i(n-q)\arg\zeta}}{4nq}
       (r^{|n-q|}-r^{n+q}),\qquad r=|\zeta| .
$$
Multiplication by $mnpq\,\zeta^{m-1}\bar\zeta^{p-1}$ and integration
gives $(\min(m,p)-mp/(m+n))/4$ when $m+n=p+q$ and zero otherwise.
Averaging over the two transpositions $m\leftrightarrow n$ and
$p\leftrightarrow q$ gives the displayed kernel. In the second formula
$D^{-1}U=(1-r^2)\operatorname{Re}(G/\zeta)/2$ gives the factor
$a_1m/(m+n)$ before averaging $m,n$.

For fixed $m,n\ge3$ the sum of the minimum over $p+q=m+n$, $p,q\ge3$
is $mn-6$. Indeed the sum over positive indices is
$\sum_{j=1}^{\min(m,n)}(m+n-2j+1)=mn$, and the four excluded terms
sum to six. Apply $2b_mb_nb_pb_q\le b_m^2b_n^2+b_p^2b_q^2$ to the
first expression in (C5). The second is bounded by Cauchy–Schwarz since
$$
 \sum_{m,n\ge3} b_{m+n-1}^2
 =\sum_{l\ge5}(l-4)b_l^2\le\mu-3\nu .
$$
This proves (C4). For general $G$ take Taylor polynomials. Their derivatives
converge in $L^2(B)$, so their squared moduli converge in $L^1(B)$.
One can keep $a_1,\mu$ fixed in $a_1 U+R-\mu$ throughout the approximation,
using the truncated sums for the coefficient bounds. The right hand side
converges and $E$ is lower semicontinuous under distributional convergence
by its supremum formula over smooth compactly supported tests.

## 3. A torsion constraint

Write $T_\Omega=Q_\Omega(0)$ and $T_B=\pi/8$. At $\omega=\theta=0$ one has
$W=c=1$, $A_n=1/(2n(n+1))$, $C_n=1/(4(n+1))$, and $B_0=1/8$.
The first term on the right of (C1) equals
$-\sum p_n(n-1)/(4(n+1))$. Thus (C1)–(C4) give
$$
 \begin{aligned}
 \frac{T_B-T_\Omega}{\pi}
 &\ge(1-\mu)\left(\frac\mu4-\frac\nu2\right)
       +\frac{3\nu^2}4-\frac{\sqrt{1-\mu}}2\,\nu\sqrt{\mu-3\nu}\\
 &=\frac{R_*^2}{12(1+R_*^2)^2}
     \left[1+y^2+\big(R_*(1-y^2)-y\big)^2\right]>0,\\
 R_*&=\sqrt{\mu/(1-\mu)},\qquad y=\sqrt{1-3\nu/\mu}.
 \end{aligned}\tag{C6}
$$
The certificate in §6 bounds the last expression strictly above
$0.01865$ whenever $0.267\le\mu\le0.72$.

For $\mu\ge0.72$ use convexity. If $r_*$ is the inradius and $d(x)$
the distance to the boundary, $r_* d-d^2/2$ is a supersolution of the
torsion equation. Indeed $d$ is concave, $|\nabla d|=1$ almost everywhere,
and $r_*-d\ge0$. The distributional assertion follows also by locally
mollifying $d$ and taking the limit. Hence the torsion function has maximum
$M\le r_*^2/2\le(1-\mu)/2\le0.14$. Its superlevel area $m(t)$ satisfies
$-m'(t)\ge4\pi$ for almost every $0<t<M$. Integrate the torsion equation
over a regular superlevel set, then use coarea, Cauchy–Schwarz and the
planar isoperimetric inequality. Explicitly, the two level integrals of
the gradient magnitude and its reciprocal are $m(t)$ and $-m'(t)$, and
their product is at least $4\pi m(t)$. Interior regularity and continuity
up to the boundary suffice for positive regular levels. Consequently
$T_\Omega/\pi\le M-2M^2\le0.1008$ by layer integration. Together with
(C6) this proves
$$
 T_\Omega/\pi>1/8-0.01865\quad\Longrightarrow\quad\mu<0.267.   \tag{C7}
$$

## 4. Two angles to test

If the comparison fails for a nondisk, continuity and (C6) give some
$0<\omega\le29/4$ with $|Q_\Omega|=|Q_B|$. Set
$\delta=|Q_B|/\pi$, $\theta_\Omega=-\arg Q_\Omega$ and
$\theta_B=-\arg Q_B$. The weak energy identity gives
$$
 \int_\Omega |\nabla u|^2=|Q_\Omega|\cos\theta_\Omega,\qquad
 \omega\int_\Omega |u|^2=|Q_\Omega|\sin\theta_\Omega .
$$
Both angles are in $(0,\pi/2)$, and
$\theta_\Omega\le h=\arctan(\omega/4)$ since
$\lambda_1(\Omega)\ge\lambda_1(B)\ge4$ by Faber–Krahn and comparison
with the square of side two containing $B$.

For a positive real shift $\sigma$ let
$P_\sigma=[(D+\sigma)^{-1}1]$. The energy of $u$ at that shift is at least
$|\int_\Omega u|^2/(\pi P_\sigma)$. Indeed one first applies
Cauchy–Schwarz to the shifted Dirichlet form on $\Omega$. Its real
resolvent integral is at most $\pi P_\sigma$, by rearrangement of the
nonnegative functions in the variational maximum of
$\int (2f-|\nabla f|^2-\sigma f^2)$. At $\sigma=25$ this gives
$$
 \cos\theta_\Omega+\frac{25}{\omega}\sin\theta_\Omega
 \ge\delta/P_{25},\qquad
 \theta_\Omega\ge l=
 \max\left(0,\arcsin\frac{\omega\delta}{P_{25}\sqrt{\omega^2+625}}
               -\arctan\frac{\omega}{25}\right).
$$
Here $\sin(\theta_\Omega+\arctan(\omega/25))$ is bounded below, which
implies the stated lower bound on the angle even beyond the sine maximum.
The same energy inequality at shift zero, followed by the first scalar
frequency check of §6, gives
$$
 \frac{T_\Omega}{\pi}\ge\frac{\delta}{\cos\theta_\Omega}
 \ge\frac{\delta}{\cos l}>\frac18-0.01865 .
$$
Thus $\mu<0.267$ by (C7).

At equal moduli one has
$\operatorname{Re}(e^{i(\theta_B+\theta_\Omega)/2}(Q_\Omega-Q_B))=0$.
It suffices to show strict negativity of
$\operatorname{Re}(e^{i\theta}(Q_\Omega-Q_B))$ at just the two angles
$$
 \theta=(\theta_B+l)/2,\qquad \theta=(\theta_B+h)/2 .           \tag{C8}
$$
Every unit vector at an intermediate angle is a nonnegative linear
combination of the two endpoint vectors.

## 5. Scalar inequalities for the modes

We use $W$ from §1 at each angle (C8). It is positive throughout the disk.
In fact $I_0(zr)$ is in the closed first quadrant with positive real
part, by the alternating real and imaginary series and $\omega/4<2$.
Its argument increases with $r$, since for $f=I_0(zr)$
$(r\operatorname{Im}(\bar f f'))'=\omega r|f|^2$. Thus
$\arg v$ lies in $(-\pi/2,0]$. Also $|v|\le1$ by subharmonicity
of $|v|^2$. We may use $c=1$ in (C4). For the intervals where the
certificate verifies $W'(1)\ge0$ in the radial variable, we use instead
$c=\cos^2(\theta/2)$. Indeed $(r V')'=\omega rW>0$ for $r>0$ and
$(r W')'=-\omega rV$. As $V$ is increasing, the minimum of $rW'$ is at
one of the endpoints, and so $W$ is increasing in this case.

Define
$$
 g(t)=\operatorname{Re}\!\left(e^{i\theta}\frac{1-v(t)^2}{s}\right),
 \qquad L_n=\int_0^1(1-nt^{n-1})g(t)\,dt,\qquad
 L_\infty=\int_0^1g(t)\,dt .
$$
The rotated real part of the first term in (C1) is $-\sum p_n L_n$.
For $x=\nu/\mu$ and $\tau=17/25$ we use
$$
 \begin{aligned}
 \frac{3\mu x^2}{4}-\frac{x}2\sqrt{\mu(1-\mu)(1-3x)}
 &\ge (3/4-\tau)\mu x^2-\frac{(1-\mu)(1-3x)}{16\tau}\\
 &\ge (3/4-\tau)\mu(x/2-1/16)-\frac{(1-\mu)(1-3x)}{16\tau}.
 \end{aligned}
$$
The first inequality is completion of a square, the second uses
$(x-1/4)^2\ge0$. The last expression is affine in $x$. Therefore
(C1), (C2) and (C4) give
$$
 \operatorname{Re}\!\left(e^{i\theta}\frac{Q_B-Q_\Omega}{\pi}\right)
 \ge\sum_{n\ge3}p_n F_n,\qquad
 F_n=L_n-(1-\mu)A_n+2\mu C_n+b_0+b_1/n,                      \tag{C9}
$$
where
$$
 b_0=-\mu(B_0+c/8)-c\left(\frac{(3/4-\tau)\mu}{16}
                   +\frac{1-\mu}{16\tau}\right),\qquad
 b_1=c\left(\frac{(3/4-\tau)\mu}{2}+\frac{3(1-\mu)}{16\tau}\right).
$$
For $n\ge96$, positivity of $C_n,b_1$ and $A_n\le 1/(2n(n+1))$
give the simpler lower bound
$$
 F_n\ge L_\infty+b_0-\frac1{2n}\ge L_\infty+b_0-\frac1{192}.   \tag{C10}
$$
Indeed $|g(t)|\le 2|u_B|\le(1-t)/2$. The last bound follows by comparison
of $|u_B|$ with the torsion function, or directly by integrating
$|(r u_B')'|=r|v|\le r$ from the center and using the boundary condition.
This gives $|L_n-L_\infty|\le1/(2(n+1))$.

The certificate verifies the strict positivity of (C9) for $3\le n<96$
and of the last expression in (C10), at the two angles and
$\mu\in\{0,0.267\}$. Affinity in $\mu$ then gives positivity for every
allowed $\mu$. Since $\sum p_n=\mu>0$ this contradicts §4, proving the
theorem.

## 6. Reproducible finite inequalities

Run `python -I -B verify_conformal.py` in this directory with
`python-flint` installed. The recorded run used version 0.9.0.
The companion output gives the subdivision counts. All checks use Arb
balls with 112-bit midpoint precision and outward error bounds, positive margin tests and recursive
bisection. An inconclusive check at the depth limit raises an exception.
The frequency cover starts from the entire closed interval $[0,29/4]$.
The check in (C6) starts from $[0.603,1.61]\times[0,1]$ in $(R_*,y)$,
which contains the required rectangle.

For the disk quantities write
$$
 H_j(s)=\sum_{l\ge0}\frac{(s/4)^l j!}{l!(l+j)!},\quad
 Q_B/\pi=\frac{H_2(s)}{8H_0(s)},\quad q=\frac{H_1(s)}{2H_0(s)},\quad
 v(r)=H_0(sr^2)/H_0(s).
$$
The formula for $P_{25}$ uses the same ratio as $Q_B/\pi$ at $s=25$.
The series through degree 32 has error at most
$(25/4)^{33}/(33!)^2/(1-(25/4)/34^2)<10^{-40}$ for all arguments
used here. The code adds this radius in each component. To improve $c$
it checks $\operatorname{Re}(i e^{i\theta/2} q)>0$, using
$W'(1)=\omega\operatorname{Re}(i e^{i\theta/2}q)$.

Write $a=\omega/4$ and $\xi=e^{i\theta/2}/H_0(s)$. Set
$$ P(t)=\sum_{p=0}^{10}(ia t)^p/(p!)^2. $$
Use
$W_{\rm pol}(t)=\operatorname{Re}(\xi P(t))=\sum w_p t^p$ and
$g_{\rm pol}(t)=\operatorname{Re}(\xi^2(P(1)^2-P(t)^2)/s)$.
The latter has a regular expression at zero. With $j=p+q$, the sums
for the three kernels are
$$
 \begin{aligned}
 A_n^{\rm pol}
 &=\sum_{p,q=0}^{10}\frac{n w_pw_q}{2(n+p)(n+q)(n+j+1)},\\
 C_n^{\rm pol}
 &=\sum_{p,q=0}^{10}\frac{n w_pw_q}{4(1+p)(n+q)(n+j+1)},\\
 L_n^{\rm pol}
 &=\sum_{\substack{0\le p,q\le10\\j>0}}
 \frac{a^{j-1}\operatorname{Re}(\xi^2 i^{j-1})}{4(p!q!)^2}
 \left(\frac{n}{n+j}-\frac1{1+j}\right).
 \end{aligned}
$$
For $L_\infty$ replace $n/(n+j)$ by one. The matrix in the script
groups terms by $j$ using
$$
 w_pw_q=\frac{a^j}{2(p!q!)^2}
       \big(\operatorname{Re}(\xi^2 i^j)+|\xi|^2\operatorname{Re}(i^{p-q})\big).
$$
Its first triple of rows supplies $L_\infty$ and $C_1=B_0$.

For the truncation, $|\xi|\le1$ since $|I_0(z)|\ge1$ by subharmonicity
and radial symmetry. Uniformly on $0\le t\le1$ the tail after degree ten
is bounded by $a\,2^{10}/((11!)^2(1-2/12^2))<a\,10^{-12}$.
Both the polynomial and the full series have modulus below $e^2<8$.
The difference of their squares is thus below $16a\,10^{-12}$, giving
$|g-g_{\rm pol}|\le8\,10^{-12}$ including the limit at zero.
Also $|W-W_{\rm pol}|\le2\,10^{-12}$. In (C3) this changes either
quadratic kernel by less than $6\,10^{-12}$, by bounding the change of
each product of two values of $W$ and using the kernel at $W=1$.
Each computed expression in (C9) or (C10) therefore has truncation
error below $10^{-9}$, the strict threshold imposed on its ball enclosure.
