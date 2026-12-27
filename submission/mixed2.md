# A radial correction and the comparison through frequency 22

Zongzheng Zhang, Tsinghua University  
Further comparison for [PC-90962](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605)

**Theorem.** Let $\Omega$ be bounded, open, planar and convex with
area $\pi$. Let $Q_\Omega$ be the integral of the zero-trace solution
of $(-\Delta+iw)u=1$ and let $B$ be the unit disk. For every nondisk,
$$
             |Q_\Omega|<|Q_B|\qquad(0\le w\le22).
$$
This extends [the preceding comparison](mixedband.md) with no new
shape restriction. The comparison at higher frequencies remains open
in general.

The preceding comparison suffices up to 17. We use its notation and
the same perimeter reduction for $17\le w\le22$. By
[the contact estimate](contact.md), we need only treat
$r=P(\Omega)/(2\pi)<1.04$. Let $F$ be a Riemann map with maximum
conformal radius at the center, and write
$$
 \begin{gathered}
 F=F(0)+a\zeta+G,\qquad G=\sum_{n\ge3}a_n\zeta^n,\\
 p_n=n|a_n|^2,\qquad a>0,\qquad 0<\mu=1-a^2=\sum p_n<0.162 .
 \end{gathered}
$$
For the last bound see §1 of the preceding comparison.
We use one additional consequence of (I4) of
[the reciprocal-derivative estimate](inverse.md). Put $r_*=1.04$.
Then
$$
 \frac{p_3}{\mu}\ge f(\mu):=
  4-\frac{4r_*(r_*-\sqrt{1-\mu})}{\mu}.
 \tag{B9}
$$
Indeed the squared modulus $X$ of the second coefficient of
$\sqrt{F'}$ is $3p_3/(4a)$. Thus $r^2-1\ge a(r-a)-p_3/4$,
or $p_3\ge4(\mu-r(r-a))$. The function $f$ is increasing here
because $(1+a^2)/(2a)<r_*$ for $0.91543<a\le1$.

## 1. More signed interactions of the reciprocal derivative

Set $t=|\zeta|^2$, $g=G'/a$, $S=g/(1+g)$ and $T=gS$.
By convexity $|S|\le t$ as in the preceding comparison. Use the
index convention
$$
 g=\sum_{n\ge3}x_n\zeta^{n-1},\qquad x_n=na_n/a,\qquad
 T=\sum_{n\ge5}y_n\zeta^{n-1}.
$$
Write $[h]=\pi^{-1}\int_B h$. For a real polynomial $d$ vanishing
at one put $I_n=\int_0^1t^n d'(t)^2dt$. All $I_n$ are positive for
the trials below. With $e>0$ and $J=16$, define
$$
 \begin{aligned}
 \Gamma_n={}&2n\left[(1+e^{-1}{\bf1}_{n>J})I_n+(1+e)I_{n+2}
       -(1+e){\bf1}_{n\le4}(I_{n+2}-I_7)\right],\\
 E_n={}&{\bf1}_{n\le J}\frac{2n I_n^2}{e}
                   \sum_{j=5}^{n-2}\frac{n+1-j}{I_j},\\
 D_{33}={}&18(1+e)(I_5-I_7),\qquad
 D_{34}=D_{43}=48(1+e)(I_6-I_7).
 \end{aligned}
$$
All other $D_{mn}$ are zero. For ordered pairs $m,n\ge3$ write
$l=m+n-1$. Then
$$
 \begin{aligned}
 [|\nabla(d\operatorname{Re}S)|^2]
 \le{}&\sum_n p_n\left(\frac{\Gamma_n}{1-\mu}
                       +\frac{\mu E_n}{(1-\mu)^2}\right)
       +\frac{\sum_{m,n}D_{mn}p_mp_n}{(1-\mu)^2}\\
 &-4\sum_{m,n:\,l\le J}I_l\operatorname{Re}(\bar x_l x_m x_n).
 \end{aligned}
 \tag{B10}
$$

To prove this, by (I7) and $S=g-T$ the energy on the left is
$2\sum I_n|x_n-y_n|^2$, with missing entries zero. Use
$T=g^2-gT$ in the cross terms through $l=J$ and keep the $g^2$
term with its sign. After dividing the energy by two, the error from
$gT$ is at most
$$
 e\sum_{j=5}^{J-2} I_j |y_j|^2+
 \frac1e\sum_{j=5}^{J-2}\frac1{I_j}
        \left|\sum_{i\ge3:\,i+j-1\le J}
                 I_{i+j-1}\bar x_{i+j-1}x_i\right|^2 .
$$
Apply Cauchy–Schwarz to each square using
$\sum_i |x_i|^2/i=\mu/(1-\mu)$. Reordering by $l=i+j-1$ gives
the $E_l$ term after multiplication by two. For $l>J$ use
$2|\bar x_l y_l|\le e^{-1}|x_l|^2+e|y_l|^2$. The two sets of
indices charged with $eI_j|y_j|^2$ are disjoint.

It remains to estimate $(1+e)\sum I_j|y_j|^2$.
Multiplication by $S/\zeta^2$ is a contraction on the Hardy space
of the disk. Applying it to each Taylor truncation and projecting
the product gives
$$
     \sum_{j=5}^k|y_j|^2\le\sum_{n=3}^{k-2}|x_n|^2 .
$$
Use this only for $k\ge7$. For $k=5,6$ use the exact coefficients
$y_5=x_3^2,\ y_6=2x_3x_4$. Multiply by $I_k-I_{k+1}\ge0$ and sum.
The result is
$$
 \sum I_j|y_j|^2
 \le \sum_{n\ge3}I_{n+2}|x_n|^2
 -\sum_{n=3,4}(I_{n+2}-I_7)|x_n|^2
 +(I_5-I_7)|x_3|^4+4(I_6-I_7)|x_3x_4|^2 .
$$
This gives exactly $\Gamma_n$ and $D_{mn}$ in (B10), counting both
orders for the mixed product. The nonnegative sums converge by
$I_n\le\|d'\|_\infty^2/(n+1)$ and the area formula. Thus (B10)
also holds for infinite supports.


## 2. A radial part of the trial

Put $U=2\operatorname{Re}G'$, $R=|G'|^2$, $\rho=1+H=|F'|^2$,
$v=I_0(\sqrt{iw t})/I_0(\sqrt{iw})$ (modified Bessel functions)
and $W+iV=e^{i\theta/2}v$. In (I5) use a second real polynomial $c$
with $c(1)=0$ and set
$$
 \psi=d\operatorname{Re} S+\mu c,\qquad
 W_0=W-(1-\mu)wc,\quad W_1=W+wd/2+\mu wc,\quad
 W_2=W+wd+\mu wc .
$$
By (I6) and the zero circular means of $U$ and $S$,
$$
 \begin{aligned}
 WH+w\rho\psi&=aW_1U+W_2R-\mu W_0,\\
 [VH\psi]&=[VdR]+\mu[Vc(R-\mu)],\\
 [|\nabla\psi|^2]&=[|\nabla(d\operatorname{Re} S)|^2]
                         +4\mu^2\int_0^1t(c')^2dt.
 \end{aligned}
$$
In particular the extra radial term only changes the weights of the
same Poisson integrals. Use the kernel $Z$ and $L_n$ from (B2) of
[the preceding comparison](mixedband.md), integrating from zero to
one with respect to $t$ unless indicated otherwise. Define
$$
 \begin{aligned}
 A_n&=2n Z_{n,n,n+1}(W_1,W_1),\quad
 C_n=n Z_{1,n,n+1}(W_0,W_2),\quad B_0=Z_{1,1,2}(W_0,W_0),\\
 h_n^{\rm pol}&=L_n+2n\int t^{n-1}d(t)V(t)\,dt-(1-\mu)A_n\\
 &\quad+\mu\left(2C_n-B_0+2\int(nt^{n-1}-1)c(t)V(t)\,dt-4\int t(c')^2\right),\\
 h_n&=h_n^{\rm pol}-\frac{\Gamma_n}{1-\mu}
                              -\frac{\mu E_n}{(1-\mu)^2}.
 \end{aligned}\tag{B11}
$$
For $L=m+n$ and $l=L-1$ let
$$
 \begin{aligned}
 G_{mn}&=2mnl\left(Z_{m,l,L}(W_1,W_2)+Z_{n,l,L}(W_1,W_2)\right),\\
 g_{mn}&=\frac1{\sqrt{mnl}}
   \left|G_{mn}-{\bf1}_{l\le J}\frac{4mnl I_l}{(1-\mu)^2}\right|,\\
 q_{mn}&=q_{mn}^{\rm pol}+D_{mn}/(1-\mu)^2,
 \end{aligned}\tag{B12}
$$
where $q_{mn}^{\rm pol}$ is exactly (B5) with the present $W_2$
and $\tau_3=6/5$, $\tau_n=1$ for $n\ge4$.

With $q_\Omega=Q_\Omega/\pi$ and
$D_\theta=\operatorname{Re}(e^{i\theta}(q_B-q_\Omega))$, the
comparison (B4) now reads
$$
 D_\theta\ge \sum h_n p_n-\sum_{m,n}q_{mn}p_mp_n
                        -a\sum_{m,n}g_{mn}\sqrt{p_mp_np_l}.
 \tag{B13}
$$
Indeed the radial changes above give (B11) using $\sum p_n=\mu$.
In subtracting (B10), the signed term adds $4mnl I_l/a^3$
to the coefficient $-aG_{mn}$ of
$\operatorname{Re}(a_ma_n\bar a_l)$ for $l\le J$.
This gives (B12) before applying the same argument as in §§2–3
of the preceding comparison. The passage to infinite support is
unchanged since all weights remain bounded, (B10) is valid for the
full series, and the signed cubic adjustment uses a finite sum.

## 3. Trials, phase and mass intervals

Use the same three directions and shifts $s$ as in §4 of the preceding
comparison. For each of the 40 frequency blocks $[u,v_0]$ of length
$1/8$ from 17 through 22, let
$\theta_*=-\arg q_B((u+v_0)/2)$ and $\delta(w)=|q_B(w)|$.
In ascending order of polynomial coefficients use the following data.

| $\theta$ | $1000d$ | $1000c$ | $e$ | $K$ | $\kappa$ | $s$ |
|---|---|---|---|---|---|---|
| $\theta_*-0.4$ | $(-53,90,-30,-7)$ | $(14,-48,-1,35)$ | $0.79$ | $0.93$ | $0.866$ | $25\delta(v_0)/162$ |
| $\theta_*-0.041$ | $(-57,97,-32,-8)$ | $(19,-60,12,29)$ | $0.53$ | $0.854$ | $0.731$ | $0$ |
| $\theta_*+0.08$ | $(-57,97,-32,-8)$ | $(19,-60,12,29)$ | $0.53$ | $0.854$ | $0.731$ | $0$ |

As in the preceding comparison the verifier checks, with
$\epsilon=(v_0-u)/(2u)<0.005$,
$$
 \begin{gathered}
 0<\theta_*-0.4<\arcsin(u\delta(u)),\\
 \arctan(v_0/5.78)+\epsilon<\theta_*+0.16,\qquad
 2\sin(0.036)\sin(0.364-\epsilon)>0.025 .
 \end{gathered}
$$
Thus it suffices to prove $D_\theta+s\mu\ge10^{-6}\mu$ in all three
directions. At an equality of moduli the first direction would force
$-\arg q_\Omega>-\arg q_B-0.072$. The other two directions then
bracket the mean of the two negative arguments, contradicting the
zero projection at that mean. These are exactly the angular
implications proved in §4 of the preceding comparison. Continuity
from 17 then gives the strict inequality.

Split the interval for $\mu$ at the following points divided by 1000.
$$
 0,\ 30,\ 60,\ 90,\ 110,\ 125,\ 135,\ 140,\ 144,\ 147,\ 150,\
 152,\ 154,\ 156,\ 158,\ 160,\ 162 .
$$
On a mass interval with left endpoint $z\ge0.14$ replace $h_n$ by
$$
     h_n+\lambda(f(z)-{\bf1}_{n=3}),\qquad \lambda=0.09(z-0.14).
$$
By (B9) the change in the right side of (B13) is nonpositive,
so this is admissible. Use no change at smaller left endpoints.
Below, all bounds on $h_n$ refer to the unmodified expression unless
this change is explicitly included.

## 4. Bounds outside the finite tables

Take $M=50$ and $N=192$. The [verifier](verify_mixed2.py) checks
$$
  -1.45+2t\le W_1,W_2\le K,\qquad |W_0|\le 2 .
 \tag{B14}
$$
These allow a bound on the kernels without charging the full
maximum of the weights. For $W'=W_1$ or $W_2$, $i\ge3$ and $t\ge1/2$,
$$
  -0.70\le-1.45+2ti/(i+1)\le i\int_0^1 x^{i-1} W'(xt)dx\le K .
$$
For $t<1/2$ the absolute value is at most $1.45$. Consequently for
$i,j\ge3$, $L\ge M+4$, and any two such weights,
$$
     4ijL |Z_{ijL}|\le K^2+3\cdot 2^{-L}<\kappa .
$$
For $3\le m\le n$, $n>M$, use the argument of (B6), with
at most two summands distinguished by index three and $L\ge M+4$.
It gives
$$
 \begin{aligned}
 |G_{mn}|&\le\kappa/2,\\
 q_{3n}&\le\kappa(5/48+1/(12(M+4))),\\
 q_{mn}&\le\kappa(1/8+1/(10(M+4)))\qquad(m\ge4).
 \end{aligned}\tag{B15}
$$

For the diagonal let
$$
 h_\infty^{\rm pol}
   =L_\infty+\mu\left(-B_0-2\int cV-4\int t(c')^2\right)
$$
where $L_\infty$ omits the term $nt^{n-1}$ from $L_n$. Here the
subscript denotes an auxiliary expression. For $n>N$ use
$$
 h_n\ge h_\infty^{\rm pol}-0.8/(N+2)-0.0015.
 \tag{B16}
$$
Indeed $|1-v|\le w(1-t)/4$ and $|v|\le1$ as in (B7), so
$|L_n-L_\infty|\le1/(2(n+1))$. Moreover
$$
 |A_n|\le\frac{1.45^2}{2n(n+1)},\qquad
 2\mu|C_n|\le\frac{2\mu\cdot1.45}{2(n+1)}.
$$
The verifier checks $|d'(t)|\le0.01+0.12(1-t)$ by the endpoint
derivative and a second derivative bound, and $|c'|<0.061$ by the
three degree-two Bernstein coefficients. Hence
$$
 2n\int t^{n-1}|(d+\mu c)V|
 \le \frac{0.02+0.24/(n+2)+2\mu\cdot0.061}{n+1}.
$$
The four bounds together cost less than $0.8/(n+1)$.
Finally $E_n=0$ and
$$
 \frac{\Gamma_n}{1-\mu}
 \le\frac{2(2+e+1/e)}{0.838}
   \left(0.0001+\frac{0.0024}{n+2}+
          \frac{0.0288}{(n+2)(n+3)}\right)<0.0015 .
$$
This proves (B16).

## 5. Enclosures in frequency and mass

The [verifier](verify_mixed2.py) uses 144-bit Arb followed by integer
bounds in units of $10^{-9}$. Here are details of the extensions
to the interpolation procedure of §5 of the preceding comparison.

First work on the whole mass range $[0,0.162]$. Each $W_j$ is
affine there. Kernel products have three degree-two Bernstein
coefficients, obtained by using the two matching endpoint pairs
and, for the middle coefficient, the average of the two mixed
endpoint pairs. This gives the coefficients of $q_{mn}^{\rm pol}$
and $G_{mn}$. For $h_n^{\rm pol}$ and $h_\infty^{\rm pol}$ the
degree is three. In the form $A(\mu)+\mu B(\mu)$ for quadratics
$A,B$, the coefficient at index $j$ is
$$
 \frac{3-j}3 A_j+\frac j3(A_{j-1}+0.162 B_{j-1}),
$$
with out-of-range terms omitted.

Fix the direction on a frequency block. Apply degree-four frequency
interpolation at five equally spaced nodes including the endpoints to
each of these mass coefficients, also to each weight at both extreme
masses. Use the same absolute allowance $10^{-6}$ as in the preceding
comparison. To justify it, on the complex disks of radius seven
used there, $10\le|\xi|\le29$ and $\|v_\pm\|_\infty\le1+29/\sqrt2<22$
by the same radial resolvent estimate. Both trial polynomials have
supremum below $1/4$, so each continued weight at either endpoint
has modulus below 31. The bound 1000 on all quantities interpolated
follows by the kernel estimate $|Z_{ijL}|\le31^2/(4ijL)$,
$|L_n|\le2(1+22^2)/10$ and substitution in (B11)–(B12).
In detail, $|G_{mn}|\le31^2/2$ and
$|q_{mn}^{\rm pol}|\le (6/5)^2 31^2/4$ even when the two kernel
weights come from different mass endpoints. For (B11) use
$|A_n|\le31^2/24$, $|C_n|\le31^2/16$, $|B_0|\le31^2/8$ and
the same bounds for mixed products. These suffice also with the
constant shift $s$ included.

At real frequency nodes the normalized Bessel denominator and disk
response use the enclosures of [the conformal verifier](verify_conformal.py),
valid through 25. For the radial numerator we use powers through
$t^{14}$. The resulting uniform error in $v$ is less than
$2(22/4)^{15}/(15!)^2<10^{-10}$ by geometric summation and the
verified denominator bound above one in modulus. Since $|v|\le1$
at the nodes, all three weights have modulus below eight and the
product bounds above give error below $10^{-8}$ in each scalar
including mixed products. The code uses the same monomial integrals
and endpoint convention for $L_\infty$ as in the preceding
comparison. Thus the interpolation remainder plus propagated
node error is bounded by
$$
     1000\cdot56^{-5}\cdot4!/4^5 +20\cdot10^{-8}<10^{-6}.
$$
For (B14) use the degree-32 radial Bernstein coefficients of the
interpolating polynomials, with this allowance on the function.
For the other scalar bounds take the extrema of the frequency
Bernstein coefficients of the interpolant and apply the allowance
outwards.

For a mass subinterval $[l_0/1000,r_0/1000]$ and degree $d_0=2,3$,
the weights to form its $k$-th Bernstein coefficient from the
original coefficients are those of the polynomial
$$
  162^{-d_0}(162-l_0+l_0 X)^{d_0-k}(162-r_0+r_0 X)^k .
$$
This follows by substituting the affine change of variable in the
Bernstein basis. The weights are nonnegative and sum to one, so
the frequency bounds propagate directly. Use lower bounds for
$h_n^{\rm pol}+s$ and upper bounds for $q_{mn}^{\rm pol}$.
For $G_{mn}$ use both bounds and subtract the signed correction of
(B12) with $(1-\mu)^{-2}$ bounded at the two mass endpoints before
taking the absolute value. Other costs in (B11)–(B12) are increasing
in mass and charged at the upper endpoint. Include the change
from (B9) as in §3, rounded downward.

## 6. Summing all interactions

Let $\widetilde h_n$ be $h_n+s$ including the change of §3.
Use (B8) with this diagonal, seeking nonnegative $b_n$ such that
$$
 \begin{aligned}
 d_{mn}&=\tfrac12(\widetilde h_m-b_m+\widetilde h_n-b_n)
                      -\mu q_{mn}-10^{-6}>0,\\
 b_l&\ge\frac{\mu(1-\mu)}4\sum_{m+n=l+1}\frac{g_{mn}^2}{d_{mn}} .
 \end{aligned}\tag{B17}
$$
Indeed bounding each cubic product in (B13) by
$(d_{mn}/\mu)p_mp_n+\mu(1-\mu)g_{mn}^2 p_l/(4d_{mn})$
and summing gives the desired $D_\theta+s\mu\ge10^{-6}\mu$.
The coefficients and total sums are bounded, using (B15)–(B17)
and $\sum p_n=\mu$.

Start with $b_3=b_4=0$. For $5\le l\le N$ process all pairs with
$m+n=l+1$, checking the gaps and assigning $b_l$ successively by
the second line of (B17). The code uses only $m\le n$, with
multiplicity two for unequal indices. For $n>M$ take (B15).
Every lower bound is rounded down and each summand in the budget
is rounded up in the integer scale. Both $\mu$ and $\mu(1-\mu)$
are bounded above at the upper mass endpoint.

Set $b_l=0.0015$ for $l>N$, independently of the separate cost
in (B16). For these outputs, after ordering, $n\ge97>M$.
Take the minimum lower bound on $\widetilde h_n-b_n$ over $n\ge97$
using (B16) for $n>N$. Combine this with the bound at $m=3$ or
the minimum over $m\ge4$, using the corresponding bound for
$q_{mn}$ in (B15). The verifier checks that the resulting common
gap lower bound $d_*$ is positive. Then, by the same harmonic
sum as in §6 of the preceding comparison,
$$
 \frac{\mu(1-\mu)}4\sum_{m+n=l+1}\frac{g_{mn}^2}{d_{mn}}
 \le \frac{\mu(1-\mu)\kappa^2}{8d_*}
      \frac{\log N-1/2}{(N+1)(N+2)}
 \le 0.0015 .
$$
Here $\sum_{m=3}^{l-2}1/(m(l+1-m))=2(H_{l-2}-3/2)/(l+1)$,
$H_k\le1+\log k$, and the verifier uses $\log N-1/2<5$.
This completes (B17) for all outputs, hence the theorem.

For reproduction with python-flint 0.9.0, assertions enabled, and
the sibling conformal verifier present, run

~~~sh
python -I -B verify_mixed2.py
~~~

The [recorded output](verify_mixed2-output.txt) covers every block.
