# An unrestricted resonance estimate through frequency 784

Zongzheng Zhang, Tsinghua University  
Post-submission research on [PC-90962](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605)

Let $\Omega$ be a convex planar section of area $\pi$, $B$ the unit
disk, $(-\Delta+i\omega)u_\Omega=1$ with zero trace, and
$q_\Omega=\pi^{-1}\int_\Omega u_\Omega$. Normalize a Riemann map by
maximizing conformal radius at its center, so
$$
 F(\zeta)=F(0)+a\zeta+\sum_{n\ge3}a_n\zeta^n,\quad a>0,\qquad
 p_n=n|a_n|^2,\qquad \mu=\sum_{n\ge3}p_n=1-a^2 .
$$
See [the conformal estimate](conformal.md) for existence and the
normalization. No coefficient support or boundary smoothness assumption
is made.

**Theorem.** For every nondisk as above,
$$
      0\le\omega\le784,\qquad \omega\mu\le0.18
       \quad\Longrightarrow\quad |q_\Omega|<|q_B| .              \tag{U1}
$$
This condition involves only one size parameter. It allows an infinite
set of resonant triples, unrestricted phases and no imposed decay of
the coefficients beyond that entailed by the hypotheses. For example,
at $\omega=256$ the threshold on $\mu$ is $0.000703125$, compared with
$0.00000011$ in [the earlier all-mode bound](mixture.md). At 784 it is
$0.18/784$. These sufficient conditions do not establish optimality
at unrestricted amplitudes.

## 1. A bound on every initial coefficient vector

Set $g=F'/a-1$ and $S=1-a/F'$. Both vanish through degree one.
By [the reciprocal-derivative argument](inverse.md) we have
$|S(\zeta)|\le|\zeta|^2$ and $S=(1-S)g$. Write $P_n$ for the
orthogonal coefficient projection onto powers $2,\ldots,n-1$,
with the Euclidean norm of Taylor coefficients. If $\mu\le u<1$ then
$$
 \|P_n S\|^2\le R_n\|P_n g\|^2,\qquad
 R_n=\left(1-\min\left\{\tfrac12,
              (n-1)\sqrt{\frac{u}{8(1-u)}}\right\}\right)^{-2}
                       \quad(n\ge5),                             \tag{U2}
$$
and we can take $R_3=R_4=1$.

Indeed multiplication by $1-S$ has operator norm at most two on
the Hardy space, by integration on circles. Analyticity allows us
to apply that estimate to the polynomial $P_ng$ and truncate the
product. For an improved bound let $M_n$ be the strictly lower
triangular matrix of multiplication by $g$ compressed to the range
of $P_n$. Then $(I+M_n)P_n S=P_n g$.
Since $|g_{j}|^2=(j+1)p_{j+1}/(1-\mu)$,
$$
 \|M_n\|_{\rm HS}^2=\sum_{j=2}^{n-3}(n-2-j)|g_j|^2
        \le\frac{(n-1)^2}{4}\frac{u}{1-u}.
$$
This uses $(n-2-j)(j+1)\le(n-1)^2/4$. The Hermitian part has
Hilbert–Schmidt norm $\|M_n\|_{\rm HS}/\sqrt2$ since the two
triangles are disjoint. Taking the real part of the inner product
with $P_n S$ proves (U2). The product $gS$ vanishes through degree
three, giving the first two cases.

Let $d(t)$ be real, polynomial, zero at one, with $t=|\zeta|^2$.
Define
$$
 G_n=2\int_0^1 t^n d'(t)^2\,dt,\qquad
 \widehat G_n=R_n G_n+\sum_{j>n}(R_j-R_{j-1})G_j .
$$
We may round $R_n$ upwards while keeping it nondecreasing, and use
$R_n=4$ beyond $N=128$. Since $G_n$ decreases to zero, summing
(U2) with weights $G_n-G_{n+1}$ gives
$$
 [|\nabla(d\operatorname{Re}S)|^2]=\sum_{n\ge3}G_n|S_{n-1}|^2
       \le \sum_{n\ge3}\frac{n\widehat G_n}{1-\mu}p_n .           \tag{U3}
$$
The equality is (I7) before taking an upper bound, with disk averages
$[\,\cdot\,]$. One can interchange the nonnegative sums by monotone
convergence. The jump at $N+1$ is charged using $G_{N+1}\le G_N$.
Bounding each initial vector separately avoids a factor four on all
of the lowest modes.

## 2. A simultaneous estimate for all products

Use the radial Bessel quotient $v$ and notation (L3) of
[the earlier support calculation](lowmodes.md), including the
bilinear kernels $Z_{ijL}$, $W+iV=e^{i\theta/2}v$,
$P=\omega d$, $W_1=W+P/2$, $W_2=W+P$. Write
$$
 \begin{aligned}
 D_\theta&=\operatorname{Re}(e^{i\theta}(q_B-q_\Omega)),\\
 A_n&=2nZ_{n,n,n+1}(W_1,W_1),\quad C_n=nZ_{1,n,n+1}(W,W_2),\\
 B_0&=Z_{1,1,2}(W,W),\qquad B_n^2=n^2 Z_{n,n,n+1}(W_2,W_2),\\
 L_n&=\int_0^1(1-nt^{n-1})
              \operatorname{Re}\frac{e^{i\theta}(1-v^2)}{i\omega}\,dt,\\
 h_n&=L_n+2n\int_0^1 t^{n-1}d(t)V(t)\,dt-A_n
          +\mu(2C_n+A_n-B_0)-\frac{n\widehat G_n}{1-\mu}.
 \end{aligned}
$$
Here $B_n\ge0$ and its last kernel index differs from that in the
support calculation. For $m,n\ge3$, put $L=m+n$ and $l=L-1$.
Then (I9), (U3) and the monomial pairing (D5)–(D6) of
[the coupling note](coupling.md) give, over ordered pairs,
$$
 D_\theta\ge\sum_{n\ge3}h_n p_n-\sum_{m,n\ge3}q_{mn}p_m p_n
              -\sum_{m,n\ge3}g_{mn}\sqrt{p_m p_n p_l}.           \tag{U4}
$$
The cubic multiplier $a\le1$ was dropped. The bounds below make
the estimates valid for infinite series by the truncation argument
after (D6). In particular the cubic sum converges absolutely by (U6)
below, or by the convolution argument (M4) for a constant weight.

Take $K\ge1$ bounding $|W_2|$ uniformly, hence also $|W_1|$.
The following choices work, using either entry of each minimum or
the smaller of the two,
$$
 \begin{aligned}
 q_{mn}&=\min\left\{K^2\left(\frac18-\frac{3}{4mn}\right),
       \sum_{p=3}^{L-3}\frac{p(L-p)}{ij} B_i B_j\right\},\\
 g_{mn}^2&=\min\left\{\frac{K^4}{4mnl},
      \frac{2B_l^2}{l}(\sqrt{n A_m}+\sqrt{m A_n})^2\right\}.
 \end{aligned}                                                   \tag{U5}
$$
Here $i=\max(m,p)$ and $j=\max(n,L-p)$.
The first entries follow by constant domination before radial
integration as in (D7), retaining the missing indices in the quartic
sum. For the second quartic bound use Cauchy–Schwarz in the outer
radial integral, since $L\ge i+1,j+1$. For the cubic term,
$|Z_{m,l,L}(W_1,W_2)|\le\sqrt{A_m/(2m)} B_l/l$ by the same argument.
Add the term with $m,n$ interchanged and multiply by $2\sqrt{mnl}$.
There is no condition requiring a triple contribution to vanish.

## 3. Absorption with a single upper bound on mass

Let $s\ge0$ be an allowed projection loss per unit $\mu$, and let
$H_n$ be lower bounds on $h_n+s$ valid for $0\le\mu\le u$.
Use nonnegative $b_n$ and $\varepsilon=10^{-15}$. Sufficient
conditions for $D_\theta>-s\mu$ are
$$
 \begin{aligned}
 d_{mn}&=\tfrac12(H_m-b_m+H_n-b_n)-u q_{mn}-\varepsilon>0,\\
 b_l&\ge\sum_{m+n=l+1}\frac{u g_{mn}^2}{4d_{mn}} .
 \end{aligned}                                                   \tag{U6}
$$
Indeed for $\mu>0$ each triple costs at most
$d_{mn}p_m p_n/\mu+\mu g_{mn}^2p_l/(4d_{mn})$.
Sum over ordered pairs using $\sum p_n=\mu$ in (U4).
For $l\le N$ the second inequality is triangular because both
input indices are strictly below $l$. For $l>N$ set $b_l$ to
half a uniform positive tail lower bound for $H_l$ rounded up.
At least one input index then exceeds or equals 65. Use
$q_{mn}\le K^2/8$ and the computed minimum of $H_j-b_j$
for $j\ge65$ and for $j\ge3$ respectively to obtain a common
lower bound $d_*>0$ in the first line. By the first cubic bound
of (U5) and (D9), the second line costs at most
$$
 \frac{5uK^4}{8d_*(N+1)(N+2)} ,
$$
since $\log(128)-1/2<5$. The verifier checks that even the rounded
down half of the tail bound covers this cost.

## 4. The continuum certificate

Run `python -I -B verify_uniform.py` with python-flint 0.9.0.
See the verifier [verify_uniform.py](verify_uniform.py) and recorded output [verify_uniform-output.txt](verify_uniform-output.txt).
It uses the same 71 closed geometric frequency blocks $[\alpha,\beta]$
as §6 of the support calculation. On each block put
$u=\lceil 10^7(0.18/\alpha)\rceil/10^7$ or a directed upper rounding
of this value. Write $\delta=|q_B|$, $c=(\alpha+\beta)/2$,
$\eta=(\beta-\alpha)/(2\alpha)$, $\theta_*=-\arg q_B(c)$.
Use three fixed directions
$$
 \theta_f=\theta_*-0.8,\quad
 \theta_-=\theta_*-\eta-0.02,\quad
 \theta_+=\tfrac12(\theta_*+\eta+\arctan(\beta/5.78)).
$$
At $\theta_f$ use $P=0$ and $s=0.02\alpha\delta(\alpha)/(\beta u)$.
At both remaining directions use $s=0$ and the degree-eight trial
from §6 of the support calculation. The constants $1/28$ and
$0.138$ in the trial generator are only used to pick a polynomial.
The checks use (U3) and the present bound $u$. No support-restricted
inequality enters them.

At any equality of moduli in the block the spectral angle bounds give
$\theta_\Omega\ge\arcsin(\alpha\delta(\alpha))>\theta_f>0$ and
$\theta_\Omega\le\arctan(\beta/5.78)$, where $\theta_U=-\arg q_U$.
The latter two strict lower tests are verified. Also
$|\theta_B-\theta_*|\le\eta$. If $\theta_\Omega\le\theta_B-0.04$,
the cosine difference at the far direction gives
$$
 D_{\theta_f}\le-2\delta(\omega)\sin(0.02)\sin(0.78-\eta)
                   <-0.02\delta(\omega).
$$
This contradicts (U6) and $\alpha\delta(\alpha)\le\omega\delta(\omega)$.
Thus the midpoint of the two response angles is between $\theta_-$
and $\theta_+$. Its projection is zero at equality, whereas (U6)
makes it strictly positive by a nonnegative linear combination.
The comparison through 14 holds already by the reciprocal-derivative
note. For a fixed section (U1)'s hypotheses persist when the
frequency decreases. Continuity therefore proves (U1).

**Radial and integer details.** Use the 176-bit Arb calculations,
degree 60 radial expansions, degree 14 frequency interpolation and
degree 100 radial Bernstein bounds of §§5–6 of the support calculation.
The same proof of the $10^{-9}$ error allowance applies to
$L_n+2n\int t^{n-1}dV\,dt-A_n$, $2C_n+A_n-B_0$, $A_n$, $B_n^2$,
$G_n$, $W_2$ and the two quantities $L_\infty,B_0$ used in the tail.
Indeed $i+1$ instead of $i+3$ in $B_i^2$ still gives an upper bound
$850^2/(4(i+1))$ on the complex contour. The radial gradient
moment is bounded there by $2(1280/7)^2/(n+1)$. These quantities
and their displayed linear combinations lie well below $10^9$ by
the same kernel norm estimates. For the real nodes the product
errors are again below $10^{-24}$ before interpolation. The variable
`G` now stores unweighted $G_n$, with no factor $n$.

For $n>N$ apply (L8) with $T_0=\sup t^{N/4}|P'|/\alpha$ in place of
$T$, and $16T_0^2/(1-u)$ as the last loss. Indeed
$n\widehat G_n=4nG_n\le8nT_0^2/(n-N/2+1)\le16T_0^2$.
The resulting bound uses $n=N+1$ in the other losses. For all
indices the coefficient of $\mu$ is taken at its lower bound if
negative, and dropped if positive. We use the first bound in (U5)
for quartics with $\max(m,n)>32$ and for cubics with $l>N$.

Integer bounds are stored in units of $10^{-15}$, with products
rescaled towards the appropriate endpoint. For square roots use
one plus the integer square root of the floor as an upper bound
in the selected units. The array `delta` stores increments in
the rounded prefix factors. In the downward accumulation $R_N$
and $R_{N-1}$ are both four throughout this run. The last jump
is charged with the bound immediately after (U3). The program
stores lower bounds on $H_n-b_n$ in place as it progresses through
(U6). The two ordered copies of an off-diagonal pair are included
in the recursion.

## 5. A criterion just in terms of perimeter

For the same frequency range one can replace $\omega\mu\le0.18$
by the simpler condition
$$
       \omega\left(\frac{P(\Omega)}{2\pi}-1\right)\le0.044.        \tag{U7}
$$
Only frequencies above 14 need checking. Set $r=P(\Omega)/(2\pi)$,
$d_0=r-1$. Then $0\le d_0<0.0032$. By (I4),
$a(r-a)\le3(r^2-1)/2$ and $a\ge1/(2r)$. This excludes the smaller
root branch, so
$$
 a\ge(r+\sqrt{6-5r^2})/2\ge1-2.04d_0 .
$$
The second inequality follows by squaring
$\sqrt{1-10d_0-5d_0^2}\ge1-5.08d_0$ in this range.
Thus $\mu\le4.08d_0$ and $4.08\cdot0.044<0.18$ as required.
This is an explicit inner bound. There remains a gap to the
[outer perimeter estimates](contact.md).
