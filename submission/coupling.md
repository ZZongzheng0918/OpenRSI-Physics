# A comparison for every convex section through frequency 10

Zongzheng Zhang, Tsinghua University  
Supplement for [Physics Commons PC-90962](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90962)

**Theorem.** Let $\Omega$ be any bounded open convex planar set of area
$\pi$. Let $u$ solve $(-\Delta+i\omega)u=1$ with zero Dirichlet data,
and put $Q_\Omega(\omega)=\int_\Omega u$. For the unit disk $B$,
$$
              |Q_\Omega(\omega)|<|Q_B(\omega)|,\qquad 0\le\omega\le 10,
$$
unless $\Omega$ is a translate of $B$.

We use the notation and results of [the conformal comparison](conformal.md)
and the heat inequalities of [§9](global.md) and [§12](curvature.md).
The [interval verifier](verify_coupling.py) is part of the proof. This
extension handles arbitrary mixtures of conformal coefficients in the stated
frequency range. It leaves a higher range of frequencies unresolved.

## 1. A split by torsional rigidity

Put $T=Q_\Omega(0)$, $\mathcal T=T/\pi$, $r=P(\Omega)/(2\pi)$.
We may suppose $r<1.12$ by Theorem 4 of §12. The threshold in this note
is $\mathcal T_*=0.1064$. If $\mathcal T\le\mathcal T_*$, we use the
spectral comparison in §§2–3 below. In the other case (C7) gives
$\mu<0.267$ for the map normalized at a point of maximum conformal radius.
The conclusion then follows from §§4–6. In particular there is no
small-deformation hypothesis on the section.

## 2. Reduction of the first case to one frequency

Here is the planar Kohler–Jobin inequality in the form needed here,
including a proof. If $\lambda_1$ is the first Dirichlet eigenvalue,
$$
                  \lambda_1(\Omega)^2\mathcal T
                  \ge \lambda_1(B)^2/8.                         \tag{D1}
$$
Let $f$ be a positive first eigenfunction with eigenvalue $\lambda$,
let $m(t)=|\{f>t\}|$, let $\phi(a)$ be its decreasing rearrangement
in area, and write $I(a)=\int_0^a\phi(s)\,ds$. On a regular level
the integral of $|\nabla f|$ is $\lambda I(m(t))$. Thus
$(-m'(t))\lambda I(m(t))\ge4\pi m(t)$ by coarea and isoperimetry.
These changes of variables are valid on interior intervals by the
coarea formula. The critical set has measure zero by interior analyticity,
and $-m'$ is bounded below by $4\pi/(\lambda\max f)$ almost everywhere,
so the inverse is Lipschitz. In particular
$$
          \eta(a)=\frac{4\pi a(-\phi'(a))}{\lambda I(a)}
                 \quad\text{satisfies}\quad 0\le\eta\le1 .
$$
In the torsion maximum of $\int_\Omega(2v-|\nabla v|^2)$ test
$v=g(f)$, $g(0)=0$, $g'(t)=m(t)/(\lambda I(m(t)))$.
This derivative is bounded since the average $I(a)/a$ is decreasing.
Layer integration and coarea give
$$
 T\ge\int_0^{\max f}\frac{m(t)^2}{\lambda I(m(t))}\,dt
       =\int_0^\pi\frac{a\eta(a)}{4\pi}\,da .
$$
On the other hand, integration by parts yields
$$
 \frac1\lambda\int_0^\pi\phi^2\,da
 =\int_0^\pi\frac{a\eta(a)}{4\pi}\left(\frac{I(a)}a\right)^2da
 \le\int_0^{A}\frac{I(a)^2}{4\pi a}\,da,\qquad A=\sqrt{8\pi T}.
$$
Indeed $A\le\pi$ by (C6), and replacing $\eta$ by the indicator of
$(0,A)$ increases the last weighted integral since $I(a)/a$ decreases.
The last expression is the Dirichlet Green quadratic form on the disk
of area $A$ for the radial source $\phi(\pi |x|^2)$. This follows by
radial integration. It is at most
$A\int_0^A\phi^2\,da/(\pi\lambda_1(B))$ by eigenvalue scaling.
This proves (D1).

The disk eigenvalue is greater than $5.78$. Indeed the regular radial
solution $J_0(\sqrt x)=\sum_{j\ge0}(-x/4)^j/(j!)^2$ is decreasing
through $5.78$ by its differentiated alternating series, and its partial
sum through $j=7$ there is positive. The first mode can be taken radial
by rotation averaging. Thus in the first case
$\lambda_1(\Omega)^2>c_*=39.22$ by (D1).

For each section let $\mathbb E$ denote the probability law assigning
Dirichlet eigenvalues $\lambda$ the squared integrals of their real
orthonormal modes divided by $\pi$. Write $x=\omega^2$ and
$R_\Omega(x)=|Q_\Omega(\sqrt x)/\pi|^2$. With independent samples
$\lambda,\gamma$ from this law,
$$
 R_\Omega(x)=\mathbb E\frac{\lambda\gamma+x}
                    {(\lambda^2+x)(\gamma^2+x)}
             =\mathbb E\frac{2\lambda}{(\lambda+\gamma)(\lambda^2+x)}.
$$
In particular $(c_*+x)R_\Omega(x)$ is increasing for the first case.
For the disk $(c_*+x)R_B(x)$ is decreasing on $[0,100]$. The verifier
checks negativity of its derivative at $100$. At any smaller $x$ the
integrand of the derivative is multiplied relative to that at $100$
by $((\lambda^2+100)/(\lambda^2+x))^2$, decreasing in $\lambda$.
Since the sign is that of $\lambda^2-c_*$, the derivative is at most
$((c_*+100)/(c_*+x))^2$ times its value at $100$. Consequently strict
comparison at $\omega=10$ suffices for the entire first case.

## 3. A spectral majorant at the endpoint

Set $\delta=|Q_B(10)|/\pi$ and $\vartheta=-\arg Q_\Omega(10)$.
If $|Q_\Omega(10)|\ge\pi\delta$, the energy tests at shifts zero and
$45$ as in §4 of the conformal comparison give
$$
 \cos\vartheta\ge\delta/\mathcal T_*,
 \qquad
 \vartheta\ge
 \arcsin\frac{10\delta}{P_{45}\sqrt{45^2+100}}
             -\arctan\frac{10}{45}.
$$
Here $P_{45}=\pi^{-1}\int_B(-\Delta+45)^{-1}1$ with Dirichlet data.
The verifier encloses $\vartheta$ strictly between $0.81$ and $0.93$.
It follows that
$$
 \operatorname{Re}\big(e^{0.87i}Q_\Omega(10)/\pi\big)
 \ge\delta\cos(0.06)>0.06355 .                                \tag{D2}
$$

For $K(p)=(4p^2-2p)e^{-p}$ the following scalar inequality holds on
$\lambda\ge6.26$.
$$
 \operatorname{Re}\frac{e^{0.87i}}{\lambda+10i}
 \le 0.0005+0.05e^{-\lambda/1000}+\frac{0.17249}{\lambda}
          -\sum_j d_j K(t_j\lambda).                           \tag{D3}
$$
The integer rows of the table specify all terms.

| | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $1000t_j$ | 1 | 2 | 4 | 8 | 10 | 18 | 20 | 40 | 50 |
| $10^7d_j$ | 4251 | 51385 | 81920 | 114936 | 708 | 141407 | 15930 | 5652 | 174146 |

The verifier bisects $[6.26,65536]$, checking on each interval that
the difference at the midpoint is greater than the radius times an
upper bound for the absolute derivative on that interval. On the rest
of the half-line use $|\lambda+10i|^{-1}\le1/65536$, $\sum d_j<1$
and $K(t_j\lambda)\le4\cdot65^2 e^{-65}$.

Take expectations in (D3), which applies since $\sqrt{c_*}>6.26$.
The heat bound (18) gives
$$
 \mathbb E e^{-\lambda/1000}\le
 1-\frac4{\sqrt{1000\pi}}+\frac{\log 2}{500}.
$$
Indeed its right side before substituting $r=1$ decreases in $r$
on $1\le r\le1.12$. Also $\mathbb E K(t\lambda)$ equals $t$ times
the second derivative of $H(s^2)$ at $s=\sqrt t$. The estimate before
(23) gives, with $r_*=1.12$,
$$
 \mathbb E K(t_j\lambda)\ge
 2t_j\left(1-\frac{0.115 r_*^2}{1-2.257r_*\sqrt{t_j}}\right).
$$
The path argument for that estimate uses only the positivity of
$1-4r\sqrt{t_j/\pi}$, which holds here. We use the estimate before the
normalization by $r^2$ in §12. Together with $\mathbb E(1/\lambda)
=\mathcal T\le\mathcal T_*$ these bounds put the expectation of the
right side of (D3) below $0.06350$, contradicting (D2).

## 4. Keeping the coefficient interactions

It remains to consider $\mathcal T>\mathcal T_*$. For a nondisk we have
$0<\mu<0.267$ by (C7). Comparison through $29/4$ is known by the
conformal comparison. Thus if this theorem fails there is an equality
of moduli at some $29/4\le\omega\le10$. As in (C8), it suffices to
obtain strict positivity of
$$
        D_\theta=\operatorname{Re}\!\left(e^{i\theta}
                         (Q_B-Q_\Omega)/\pi\right)
$$
at the two ends of an interval of length less than $\pi$ containing
$(\theta_B+\theta_\Omega)/2$, where $\theta_U=-\arg Q_U$.
The two directions in §6 will have this property.

Recall from (C1)–(C4) that $p_n=n|a_n|^2$, $\sum_{n\ge3}p_n=\mu$,
$a_1=\sqrt{1-\mu}$, $G=\sum_{n\ge3}a_n\zeta^n$,
$U=2\operatorname{Re}G'$, $R=|G'|^2$, and
$W=\operatorname{Re}(e^{i\theta/2}I_0(z\sqrt t)/I_0(z))$ for
$t=|\zeta|^2$, $z^2=i\omega$. In this section use the quadratic
polynomial envelope $0\le W(t)\le P(t)=\sum_{j=0}^2 P_j t^j$ of §6,
with $P(t)\le\sqrt c$.
Define
$$
 h_n=L_n-(1-\mu)A_n+\mu(2C_n-B_0),\qquad
 h_\infty=L_\infty-\mu B_0 .
$$
Before bounding the two terms in (C5), the calculation there gives
$$
 D_\theta\ge \sum_{n\ge3} h_n p_n
              -E(WR)-2a_1[WU D^{-1}(WR)] .                    \tag{D4}
$$
Here the inverse operator uses the disk. We now estimate the last two
terms with their indices retained.

For positive integers $i,j,L$ set
$$
 Z(i,j,L)=\sum_{\alpha,\beta=0}^2
 \frac{P_\alpha P_\beta}
 {4(i+\alpha)(j+\beta)(L+\alpha+\beta)} .
$$
For $m,n\ge3$, put $L=m+n$, and define
$$
 \begin{aligned}
 q_{mn}&=\sum_{p=3}^{L-3}p(L-p)
             Z(\max(m,p),\max(n,L-p),L),\\
 g_{mn}&=\frac{2mn(L-1)}{\sqrt{mn(L-1)}}
      \big(Z(m,L-1,L)+Z(n,L-1,L)\big).
 \end{aligned}                                                \tag{D5}
$$
The result, with sums over ordered pairs, is
$$
 E(WR)\le \sum_{m,n}q_{mn}p_mp_n,\qquad
 2a_1[WU D^{-1}(WR)]
 \le \sqrt{1-\mu}\sum_{m,n}g_{mn}\sqrt{p_mp_np_{m+n-1}} .       \tag{D6}
$$
To verify it first take a polynomial $G$. Replace the coefficients by
their absolute values and both weights by $P$ using the nonnegative
radial Green kernels of §2 of the conformal comparison. This step is
made before expanding $P$ into monomials, since its coefficients need
not be positive. For the fourth degree term the indices satisfy
$m+n=p+q=L$. The factors in the Green pairing are
$P\zeta^{m-1}\bar\zeta^{p-1}$ and $P\zeta^{n-1}\bar\zeta^{q-1}$.
Their angular frequencies are opposite. The monomial inversion in
(C5), with exponents increased by the powers of $t$ in $P$, gives
$Z(\max(m,p),\max(n,q),L)$. Multiply by $mnpq$ and the four coefficient
moduli. Use
$$
 2|a_m a_n a_p a_q|\le |a_m a_n|^2+|a_p a_q|^2 .
$$
Interchanging the two index pairs leaves the weight unchanged, giving
the first row of (D5). For the third degree term put $l=m+n-1$. The
positive angular part of $U$ of frequency $m-1$ pairs with
$\zeta^{n-1}\bar\zeta^{l-1}$ in $R$. Together with the conjugate term
and the outer factor two, this contributes the kernel
$4mnl Z(m,l,L)$ before multiplication by $a_1|a_ma_na_l|$.
Average over $m,n$ to get $g_{mn}$. For Taylor truncations $G_j$, the quartic estimate just proved and
(D7) bound $WR_j=W|G'_j|^2$ uniformly in $H^{-1}$. Its distributional
limit is $WR$ by strong $L^2$ convergence of the derivatives, hence
the convergence is also weak in $H^{-1}$. The norm squared is weakly
lower semicontinuous. The other factor $WU_j$ converges strongly in
$L^2$ and thus in $H^{-1}$, proving convergence of the cubic pairing.
The nonnegative right sides increase to their full sums, which are
finite by (D7) and the estimates below.

For $\max(m,n)>26$ the verifier replaces these weights by
$$
         q_{mn}=c/8,\qquad
         g_{mn}=c/(2\sqrt{mn(m+n-1)}) .                       \tag{D7}
$$
These upper bounds follow from (C5) by replacing $P$ with the constant
$\sqrt c$ before the kernel calculation. For the fourth degree term
one gets $c(1/8-3/(4mn))\le c/8$ after summation over $p$. The upper
bound for $g_{mn}$ holds for all $m,n$.

## 5. A triangular bound for the third degree terms

Choose nonnegative numbers $b_n$ and define
$$
     d_{mn}=\frac{h_m+h_n-b_m-b_n}{2}-\mu q_{mn}-10^{-6}.
$$
We will verify $d_{mn}>0$ for all pairs and
$$
 b_l\ge \frac{\mu(1-\mu)}4
               \sum_{\substack{m+n=l+1\\m,n\ge3}}
               \frac{g_{mn}^2}{d_{mn}}\qquad(l\ge3).            \tag{D8}
$$
This implies strict positivity, since with $l=m+n-1$ one has
$$
 \sqrt{1-\mu}\,g_{mn}\sqrt{p_mp_np_l}
 \le \frac{d_{mn}}{\mu}p_mp_n+
                 \frac{\mu(1-\mu)g_{mn}^2}{4d_{mn}}p_l .
$$
Summing, using (D8) and $\sum p_n=\mu$, gives $D_\theta\ge10^{-6}\mu$
in (D4). The key feature is $m,n\le l-2$ in (D8). The numbers $b_l$
can be assigned successively without a fixed point calculation.

Specifically set $N=80$ and $b_3=b_4=0$. For $5\le l\le N$ take
the verified upper bound on the right of (D8), using only the
coefficients already constructed. For all $l>N$ take $b_l=1/250$.
For $n>N$ use $h_n\ge h_\infty-1/(2(N+1))$, from the proof of
(C10). Check the finitely many $d_{mn}$ with $m,n\le N$ directly.
When either index is larger, use the last bound on $h_n-b_n$ for
that index, and the minimum of all finite and infinite bounds for
the other. With (D7) this gives a verified common positive lower
bound $d_*$ on every $d_{mn}$.

For $l>N$ the right side of (D8) is at most
$$
 \frac{\mu(1-\mu)c^2}{8d_*}
 \frac{H_{l-2}-3/2}{l(l+1)}
 \le\frac{\mu(1-\mu)c^2}{8d_*}
 \frac{\log N-1/2}{(N+1)(N+2)},                                \tag{D9}
$$
where $H_j$ denotes a harmonic number in this formula only.
Indeed $\sum_{m=3}^{l-2}1/(m(l+1-m))=2(H_{l-2}-3/2)/(l+1)$,
$H_j\le1+\log j$, and $(\log(l-2)-1/2)/(l(l+1))$ decreases for
$l\ge81$. The verifier checks that (D9) is below $1/250$.

All these tests use 16 equal subintervals of $[0,0.267]$ for $\mu$.
On each subinterval $h_n$ is bounded below by affine interpolation
of the two endpoint bounds for the entire range. Both $\mu q_{mn}$
and $\mu(1-\mu)$ can be bounded above at the right endpoint since
$\mu<1/2$. This proves (D8) on the whole range.

## 6. The finite frequency checks

We use the following polynomials $P$ in (D5).

| Frequency band | $1000P_0$ | $1000P_1$ | $1000P_2$ |
|---|---:|---:|---:|
| $[29/4,35/4]$ | 355 | 890 | -310 |
| $[35/4,19/2]$ | 248 | 1010 | -332 |
| $[19/2,10]$ | 190 | 1080 | -353 |

Each is increasing, so $c=P(1)^2$. Split into blocks $[a,b]$ of
width $1/32$. Write $\delta(w)=|Q_B(w)|/\pi$,
$\theta_*=\theta_B((a+b)/2)$ and $\epsilon=(b-a)/(2a)$. Use the fixed
directions
$$
 \frac12\left(\theta_*-\epsilon+
       \arcsin\frac{a\delta(a)}{P_{45}\sqrt{45^2+b^2}}
                         -\arctan\frac b{45}\right),\qquad
 \frac12\left(\theta_*+\epsilon+\arctan\frac b4\right).
$$
These enclose the desired direction at equality by the shifted energy
argument of §3 and the upper angle bound in (C8). Indeed $w\delta(w)$
is increasing by the positive representation of $R_B$ in §2,
and $|\theta_B'(w)|\le1/w$ by spectral expansion and the energy identity.
Both test angles are between zero and $\pi/2$.

For each fixed direction the program tests at $w=a,b$ that $0<W<P$
on $0\le t\le1$. It also computes lower bounds for $h_n$ at $\mu=0$
and $0.267$, for $3\le n\le80$ and $n=\infty$. The following details
justify using only the block endpoints.

* The disk resolvent has $L^\infty$ norm at most $1/4$ by domination
  with the real zero-frequency Green operator, whose value on the
  constant source one is $(1-t)/4$. This domination follows by integrating
  the Dirichlet heat semigroup in absolute value. From the equation for
  $v$ with boundary value one and $|v|\le1$, its first two frequency
  derivatives have bounds $1/4,1/8$. For $u_B$ the corresponding three
  bounds are $1/4,1/16,1/32$. Thus $|\partial_w^2 g|\le1/8$ for
  $g=\operatorname{Re}(e^{i\theta}u_B(1+v))$ and
  $|\partial_w^2 L_n|\le1/4$.
* Each quadratic quantity in (C3) has second derivative bounded by
  $2((1/4)^2+1/8)$ times its value for $W=1$ by its positive kernel.
  Using $A_n(1)=1/(2n(n+1))$, $C_n(1)=1/(4(n+1))$ and $B_0(1)=1/8$
  gives $|\partial_w^2 h_n|\le1/2$, including the infinite index.
  Linear interpolation therefore costs at most $1/65536$ for $W$
  and $1/16384$ for $h_n$.
* Use the degree ten numerator and matrix formulas of §6 of the conformal
  comparison. Here $w/4\le2.5$. The numerator tail is bounded by
  $2.5^{11}/((11!)^2(1-2.5/12^2))<2\cdot10^{-11}$. Since
  $|1/I_0(z)|\le1$ and $|v|\le1$, the errors in $W$ and in $g$
  are each below $10^{-9}$, using $w\ge29/4$ for the quotient in $g$.
  The same product estimate in (C3) gives errors below $10^{-7}$
  in $h_n$. The program allows $10^{-7}$ in all these tests.
  The common denominator and disk response use the degree 32 ball
  enclosure of the conformal comparison. For the real shift $45$ the
  degree 42 enclosure has tail at most
  $(45/4)^{43}/((43!)^2(1-(45/4)/44^2))<10^{-50}$.
* To check $W$ against zero and $P$, the polynomial approximations
  to $W$ and $P-W$ are converted to the degree 64 Bernstein basis.
  The coefficient of index $k$ for a monomial $t^i$ is
  $\binom{k}{i}/\binom{64}{i}$, zero for $i>k$. Strict lower bounds
  for all coefficients give the same bound everywhere. The program
  subtracts the interpolation and truncation allowances above.

The scalar checks of §2 use $Q_B/\pi=H_2(iw)/(8H_0(iw))$ in the
series notation of the conformal comparison and
$\partial_w H_j(iw)=i H_{j+1}(iw)/(4(j+1))$.

For reproduction, run the two verifiers in order with Python and
python-flint 0.9.0. The second imports the matrix and disk ball
functions of the first. It uses 112-bit Arb precision. The
[recorded output](verify_coupling-output.txt) includes the continuous
spectral test, the three frequency bands, and the coefficient tails.

~~~sh
python -I -B verify_conformal.py
python -I -B verify_coupling.py
~~~
