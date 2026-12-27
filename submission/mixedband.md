# A comparison through frequency 17 for arbitrary convex sections

Zongzheng Zhang, Tsinghua University  
Research supplement for [Physics Commons PC-90962](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605)

**Theorem.** On a bounded open convex planar domain $U$ of area $\pi$
write $q_U=\pi^{-1}\int_U u_U$ for the response to
$(-\Delta+i\omega)u_U=1$ with zero Dirichlet boundary data. For the
unit disk $B$ and every such $\Omega$ other than a translate of $B$,
$$
                 |q_\Omega|<|q_B|\qquad (0\le\omega\le17).
$$
The theorem imposes no additional smoothness, symmetry or support
hypotheses. It leaves the general comparison above 17 open.

The [reciprocal-derivative estimate](inverse.md) proves the claim
through 14. The [perimeter comparison at contact](contact.md) excludes
$r=P(\Omega)/(2\pi)\ge1.04$ at every frequency. For the remaining
range $14\le\omega\le17$, $r<1.04$, the proof retains the signs of
the first two cubic interactions in the trial energy. These terms
partially cancel terms from the Poisson inverse. A weighted estimate
on the quartic interactions then permits a triangular argument for
all resonant indices. We use the earlier notation in (I5)–(I9) of
the reciprocal-derivative estimate and (D5)–(D9) of
[the coefficient comparison](coupling.md).

## 1. Normalization

Use a Riemann map $F$ based at a maximum of the conformal radius.
Write
$$
 F(\zeta)=F(0)+a\zeta+G(\zeta),\qquad
 G=\sum_{n\ge3}a_n\zeta^n,\quad a>0,\quad
 p_n=n|a_n|^2,\qquad \mu=\sum p_n=1-a^2 .
$$
We have $0<\mu<0.162$. Indeed $a\ge1/(2r)>0.48$ by the
inradius bound in §2 of [the reciprocal-derivative estimate](inverse.md).
From (I4), putting $X$ equal to the squared modulus of the second
Taylor coefficient of $\sqrt{F'}$, we have
$$
 r^2-1\ge a(r-a)-aX/3,\qquad
 r^2-1\ge(2/3)a(r-a)+X^2/2 .
$$
Use the first bound for $X\le0.106$ and the second otherwise.
After substitution of $0.106$ for $X$, each right side minus $r^2-1$
is decreasing in $r$ and concave in $a$. Both differences are strictly
positive at $r=1.04$ and $a=0.48,0.91543$ by substitution. Thus
$a>0.91543$, as required.

Put $t=|\zeta|^2$, $g=G'/a$ and $S=1-a/F'=g/(1+g)$.
By the convex mapping estimate in §3 of the same note, $|S|\le t$.
Write $\langle\cdot\rangle$ for circular means, and $[\,\cdot\,]$
for disk averages. Set $w=\omega$ and
$$
 v=\frac{I_0(\sqrt{iw}\sqrt t)}{I_0(\sqrt{iw})},\qquad
 W+iV=e^{i\theta/2}v,\qquad
 D_\theta=\operatorname{Re}(e^{i\theta}(q_B-q_\Omega)).
$$
Choose a real polynomial $d$ with $d(1)=0$. The trial is
$\psi=d(t)\operatorname{Re}S$, and we use
$W_1=W+wd/2$, $W_2=W+wd$.

## 2. Signed correction to the cubic interactions

The harmonic trial identity (I7) gives
$[|\nabla\psi|^2]=2\int_0^1 t\,d'(t)^2\langle |S|^2\rangle\,dt$.
Use the exact identity $S=g-gS$, and write $g_{\ge6}$ for the part
of $g$ of degrees at least six. For degrees four and five, $gS$ has
exactly the same coefficients as $g^2$, since $gS-g^2=-g^2S$.
The other cross terms can be bounded with any $e>0$ by
$2|\langle\bar g_{\ge6}gS\rangle|
 \le e\langle|gS|^2\rangle+e^{-1}\langle|g_{\ge6}|^2\rangle$.
Consequently, writing $g_{<6}=g-g_{\ge6}$,
$$
 \langle|S|^2\rangle\le
 (1+(1+e)t^2)\langle |g|^2\rangle+
 e^{-1}\langle |g_{\ge6}|^2\rangle-
 2\operatorname{Re}\langle\overline{g_{<6}}\,g^2\rangle .
 \tag{B1}
$$
Define
$$
 I_j=\int_0^1 t^j d'(t)^2\,dt,\qquad
 \Gamma_n=2n\left((1+e^{-1}{\bf1}_{n\ge7}) I_n+(1+e)I_{n+2}\right).
$$
In particular the threshold for the extra diagonal cost in the
indexing of $F$ is $n=7$. Use the radial kernels
$$
 Z_{ijL}(f,h)=\frac14\int_0^1 t^{L-1}
   \left(\int_0^1 x^{i-1}f(xt)\,dx\right)
   \left(\int_0^1 y^{j-1}h(yt)\,dy\right)dt .
$$
Set
$$
 \begin{aligned}
 L_n&=\int_0^1(1-nt^{n-1})\operatorname{Re}
               \frac{e^{i\theta}(1-v^2)}{iw}\,dt,\\
 A_n&=2n Z_{n,n,n+1}(W_1,W_1),\qquad
 C_n=n Z_{1,n,n+1}(W,W_2),\qquad B_0=Z_{1,1,2}(W,W),\\
 h_n&=L_n-(1-\mu)A_n+\mu(2C_n-B_0)
       +2n\int_0^1t^{n-1}d(t)V(t)\,dt-\Gamma_n/(1-\mu).
 \end{aligned}
 \tag{B2}
$$
For ordered $m,n\ge3$ put $L=m+n$, $l=L-1$ and
$$
 \begin{aligned}
 G_{mn}&=2mnl\big(Z_{m,l,L}(W_1,W_2)+Z_{n,l,L}(W_1,W_2)\big),\\
 g_{mn}&=\frac1{\sqrt{mnl}}
       \left|G_{mn}-{\bf1}_{l\le6}\frac{4mnl I_l}{(1-\mu)^2}\right|.
 \end{aligned}
 \tag{B3}
$$
The result of the variational test is
$$
 D_\theta\ge\sum h_n p_n
 -\sum_{m,n}q_{mn}p_mp_n
 -\sqrt{1-\mu}\sum_{m,n}g_{mn}\sqrt{p_mp_np_l},
 \tag{B4}
$$
with the quartic bounds $q_{mn}$ specified below.

To check the sign and factor, insert (B1) in (I5)–(I9). The cross
term of (B1) contributes **positively** to the lower bound, with
coefficient $4mnl I_l/a^3$ on
$\operatorname{Re}(a_ma_n\bar a_l)$ for $l\le6$. There are both
orders for distinct $m,n$. The Poisson term in (I9), after averaging
the two orders as in (D5), has coefficient $-aG_{mn}$ on that same
product. Combining them before taking the absolute value gives (B3).
The signed correction uses finitely many coefficients. The passage
to general conformal maps is as in (I7) and (D6). Specifically the
Taylor truncations of $G'$ converge in $L^2$, their squared moduli
in $L^1$, and the quartic bound below gives a uniform negative
Sobolev norm bound on the weighted squared moduli. This yields weak
convergence in $H^{-1}$, lower semicontinuity for the quartic energy,
and convergence for its pairing with the strongly convergent linear
factor. The argument uses no univalence assumption on truncations.

## 3. Quartic bounds

Put $\tau_3=\rho$, $\tau_n=1$ for $n\ge4$, with $\rho>1$ fixed
for each direction. For $p+q=m+n=L$, all indices at least three,
put $i=\max(m,p)$, $j=\max(n,q)$.
The quartic estimate of (D6) holds with
$$
 q_{mn}=\sum_{p+q=L} pq\frac{\tau_p\tau_q}{\tau_m\tau_n}
 \frac12\left(\frac ij Z_{i,i,L}(W_2,W_2)
             +\frac ji Z_{j,j,L}(W_2,W_2)\right).
 \tag{B5}
$$
Indeed in the monomial calculation, the absolute value of
$Z_{i,j,L}(W_2,W_2)$ is at most the parenthesized average by
weighted arithmetic–geometric mean in the outer integral.
Apply
$$
 2|a_ma_na_pa_q|\le
 \frac{\tau_p\tau_q}{\tau_m\tau_n}|a_ma_n|^2+
 \frac{\tau_m\tau_n}{\tau_p\tau_q}|a_pa_q|^2 .
$$
The two orders give equal totals after exchanging the index pairs,
proving (B5).

For $\max(m,n)>26$ we use simpler bounds. Suppose $m\le n$, and
let $c=0.922$. The verifier checks $|W_1|,|W_2|<0.96$.
Substituting constant absolute weights in the kernels as in (D7)
gives
$$
 \begin{aligned}
 |G_{mn}|&\le c/2,\\
 q_{3n}&\le c\left(\frac1{8\rho}+
                         \frac{1-1/\rho}{60}\right),\\
 q_{mn}&\le c\left(\frac18+\frac{\rho-1}{60}\right)
                                 &&(m\ge4).
 \end{aligned}
 \tag{B6}
$$
In fact the sum without $\tau$ is bounded by $c/8$ and each
individual summand by $c/(4L)$. At most two summands have $p=3$
or $q=3$, with $L\ge30$, which gives the two displayed refinements.

## 4. Three directions

Split $[14,17]$ into 24 equal blocks $[u,v_0]$ of width $1/8$.
Let $\theta_*=-\arg q_B((u+v_0)/2)$, $\delta=|q_B|$ and
$\epsilon=(v_0-u)/(2u)<0.005$. For each block use the following
directions, polynomials and constants. The entries of $1000d$ are
in ascending order of powers of $t$. Write $s$ for an additive
constant in each $h_n$.

| Direction | $1000d$ | $e$ | $\rho$ | $s$ |
|---|---|---|---|---|
| $\theta_*-0.4$ | $(-47,74,-12,-15)$ | $1/2$ | $6/5$ | $25\delta(v_0)/162$ |
| $\theta_*-0.041$ | $(-49,87,-31,-7)$ | $2/5$ | $13/10$ | $0$ |
| $\theta_*+0.08$ | $(-49,87,-31,-7)$ | $2/5$ | $13/10$ | $0$ |

The checks of §§5–6 give $D_\theta+s\mu\ge10^{-6}\mu$ at each
of these directions. We show that this suffices. At an equality of
moduli write $\theta_U=-\arg q_U$. The spectral facts of §1 of
[the reciprocal-derivative estimate](inverse.md) imply
$$
 |\theta_B-\theta_*|\le\epsilon,\qquad
 \arcsin(u\delta(u))\le\theta_\Omega\le\arctan(v_0/5.78).
$$
The first direction is positive and strictly below this lower bound
on $\theta_\Omega$, as checked by the verifier. Also $D_{\theta_*-0.4}
>-0.025\delta(v_0)\ge-0.025\delta(w)$ since $\delta$ is decreasing.
If $\theta_\Omega\le\theta_B-0.072$, let
$x=\theta_B-\theta_*+0.4$. At equality we would have
$$
 D_{\theta_*-0.4}\le
 \delta(w)(\cos x-\cos(x-0.072))\le
 -2\delta(w)\sin(0.036)\sin(0.364-\epsilon)<-0.025\delta(w).
$$
Thus $\theta_\Omega>\theta_B-0.072$. The last two directions now
bracket $(\theta_B+\theta_\Omega)/2$, since the verifier checks
$\arctan(v_0/5.78)+\epsilon<\theta_*+0.16$. Their projections are
strictly positive, hence so is the projection at the mean angle by
positive linear combination. This contradicts equality of moduli,
which makes that projection zero. Continuity from 14 proves the
claimed strict inequality.

## 5. Uniform scalar checks

Here are the conventions for the [verifier](verify_mixedband.py).
It uses Arb at 144 bits, then integer arithmetic for the recursion.
On a block keep the direction and $d$ fixed. Use the five equally
spaced frequency nodes including both endpoints. Interpolate the
weights $W_1,W_2$ for each $t$, the quantities $h_n$ in (B2) at
$\mu=0,0.162$, the raw signed $G_{mn}$, and the bound (B5). Each
uses a common absolute allowance of $10^{-6}$. Also include the
auxiliary $h_\infty=L_\infty-\mu B_0$, with
$L_\infty=\int_0^1\operatorname{Re}(e^{i\theta}(1-v^2)/(iw))\,dt$.

**Interpolation error.** On any disk of radius seven about a real
frequency in this range, extend $v,\bar v$ holomorphically by
$v_\pm=1\mp i\xi(D\pm i\xi)^{-1}1$ for complex $\xi$, with $D$ the
disk Dirichlet Laplacian. Extend real and imaginary parts by the
corresponding half-sums and differences divided by $2i$, with opposite
phase factors in the two terms. For example the radial integrand
in $L_\infty$ extends as
$(e^{i\theta}(1-v_+^2)-e^{-i\theta}(1-v_-^2))/(2i\xi)$.
By spectral expansion $\|v_\pm\|_2\le2$ with normalized measure,
since $|\lambda\pm i\xi|\ge\lambda/2$ there. The radial inverse
estimate $\|D^{-1}f\|_\infty\le(\sqrt2/4)\|f\|_2$ follows by
integrating the radial equation and applying Cauchy–Schwarz to
$\frac14\int_0^1\log(1/t)|f(t)|\,dt$. Thus
$\|v_\pm\|_\infty\le1+24/\sqrt2<18$. Both weights in the kernels
have modulus below 24, since $\|d\|_\infty<1/4$.

The common bound 1000 holds for all interpolated functions there.
For instance $|L_n|\le 2(1+18^2)/7$ and
$|Z_{ijL}(f,h)|\le\|f\|_\infty\|h\|_\infty/(4ijL)$.
Thus $|G_{mn}|\le24^2/2$ and (B5) is bounded by
$1.3^2\cdot24^2/4$ even if all ratios are replaced by $1.3^2$.
The remaining terms of (B2) satisfy the common bound by substitution
with $|d'|\le0.13$ and $n\ge3$.

Cauchy's derivative bound and the real interpolation remainder give
a cost of at most
$1000\cdot56^{-5}\cdot4!/4^5$. Indeed on an interval of length
$1/8$ the product of distances to the five nodes is at most
$(1/8)^5 4!/4^5$, by bounding factors from the two endpoints of the
subinterval containing the evaluation point.

**Node error.** The disk quantities use the degree 32 enclosures in
[the conformal verifier](verify_conformal.py), valid up to 25.
For the radial variable, truncate the numerator series of $v$ at
power 12 of $t$. The absolute error is less than
$2(17/4)^{13}/(13!)^2<10^{-10}$ since the verifier checks that
the denominator has modulus above one. At real nodes $|v|\le1$ and
each weight has modulus below six even using only $\|d\|_\infty<1/4$.
Thus an error of $10^{-8}$ suffices for each scalar at the nodes,
by the product bounds just used. The kernels are applied to monomials
by
$Z_{ijL}(t^a,t^b)=1/(4(i+a)(j+b)(L+a+b))$.
For $L_n$ the multiplier on $W_i V_j/w$ is
$2(n/(n+i+j)-1/(i+j+1))$. For $L_\infty$ replace $n/(n+i+j)$ by
one, using $2W(1)V(1)=\sin\theta$. Its truncated endpoint value
also lies within the preceding product allowance.

The inverse degree-four Bernstein evaluation matrix has maximum
absolute row sum below 20, as checked directly. Thus interpolation
plus propagated node errors is below $10^{-6}$. The weight bounds
use the degree 32 Bernstein basis in $t$ on the resulting radial
polynomials. For the scalar tests we take the minimum or maximum
over the frequency Bernstein coefficients and apply the allowance
outwards.

**Infinite diagonal.** For $n>112$ the verifier uses
$$
 h_n\ge h_\infty-0.6/113-0.002 .
 \tag{B7}
$$
The cost from $L_n$ and $A_n$ together is at most $1/(2n)$ by
$|1-v|\le w(1-t)/4$ and $|W_1|\le1$ as in (C10).
The $C_n$ loss is at most $0.162/(2(n+1))$. Both polynomials satisfy
$|d'(t)|\le0.01+0.12(1-t)$ by the checked endpoint derivative and
second derivative bounds. Hence
$$
 \begin{aligned}
 2n\int_0^1 t^{n-1}|dV|\,dt
 &\le\frac{0.02}{n+1}+\frac{0.24}{(n+1)(n+2)}<0.0002,\\
 \Gamma_n/(1-\mu)&\le
 \frac{9.8}{0.838}\left(0.0001+\frac{0.0024}{n+2}
                  +\frac{0.0288}{(n+2)(n+3)}\right)<0.0015 .
 \end{aligned}
$$
Together these bounds prove (B7).

## 6. Triangular certificate

Use $N=112$ and split $[0,0.162]$ into 27 intervals of length
$0.006$. On each, seek nonnegative $b_n$ with
$$
 \begin{aligned}
 d_{mn}&=\tfrac12(h_m+s-b_m+h_n+s-b_n)-\mu q_{mn}-10^{-6}>0,\\
 b_l&\ge\frac{\mu(1-\mu)}4
       \sum_{\substack{m+n=l+1\\m,n\ge3}}\frac{g_{mn}^2}{d_{mn}} .
 \end{aligned}
 \tag{B8}
$$
As in (D8), use
$$
 \sqrt{1-\mu}\,g_{mn}\sqrt{p_mp_np_l}
 \le (d_{mn}/\mu)p_mp_n+
       \frac{\mu(1-\mu)g_{mn}^2}{4d_{mn}}p_l .
$$
Summing proves $D_\theta+s\mu\ge10^{-6}\mu$ by (B4) and
$\sum p_n=\mu$.

The lower bounds on $h_n$ are interpolated linearly from the two
extreme masses, valid by concavity in $\mu$. Thus the lower bound
for the first line of (B8) is checked at both mass endpoints of
each interval. In the second line use $\mu(1-\mu)$ at its upper
endpoint. For $l\le6$ take the largest absolute corrected numerator
in (B3) over both mass endpoints and all frequency Bernstein
coefficients, adding the frequency allowance. This works by
monotonicity of $(1-\mu)^{-2}$. Elsewhere use the absolute raw
numerator bound or (B6). The integer scale is $10^9$ with lower
bounds rounded down and upper bounds up, including rounding each
summand of the second line upwards at this scale.

Set $b_3=b_4=0$. The verifier assigns $b_l$ successively from (B8)
for $5\le l\le N$, and sets $b_l=0.003$ for $l>N$.
All pairs with both indices through $N$ are checked explicitly.
When $n>N$ use (B7), (B6), and either the bound for $m=3$ or the
minimum of all lower bounds for $h_m+s-b_m$ with $m\ge4$.
By symmetry this covers all remaining pairs.

For $l>N$ let $d_*$ be the common positive lower bound obtained
on pairs with $m+n=l+1$, taking the minimum over all such $l$.
The right side of (B8) is bounded as in (D9) by
$$
 \frac{\mu(1-\mu)c^2}{8d_*}\,
 \frac{\log N-1/2}{(N+1)(N+2)} .
$$
This uses $\sum_{m=3}^{l-2}1/(m(l+1-m))=2(H_{l-2}-3/2)/(l+1)$
where $H_j$ is the harmonic number. The verifier substitutes
$\log N-1/2<4.3$ and checks the result against $0.003$.

Run the [verifier](verify_mixedband.py) with python-flint 0.9.0,
assertions enabled, and the sibling conformal verifier present.
The [recorded output](verify_mixedband-output.txt) covers every block.

~~~sh
python -I -B verify_mixedband.py
~~~
