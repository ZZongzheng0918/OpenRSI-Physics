# Unrestricted amplitudes on angular supports without additive decompositions

Zongzheng Zhang, Tsinghua University  
Research supplement for [Physics Commons PC-90962](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90962)

**Theorem.** Let $\Omega$ be a bounded open convex planar domain of
area $\pi$, and $B$ the unit disk. Write $Q_U=\int_U u_U$, with
$(-\Delta+i\omega)u_U=1$ and zero Dirichlet data. Suppose there is
a conformal parametrization $F:B\to\Omega$ with
$$
 F'(\zeta)=a(1+g(\zeta)),\qquad a>0,\qquad
 g(\zeta)=\sum_{j\in J} b_j\zeta^j,\quad J\subset\{2,3,\ldots\}.
$$
Here $J$ is the support, so each displayed coefficient is nonzero.
Assume that no element of $J$ is a sum of two or more elements of
$J$, allowing repetitions. Then
$$
        |Q_\Omega|<|Q_B|\qquad (0\le\omega\le784)
$$
unless $\Omega$ is a translate of $B$. There is no further restriction
on amplitudes, phases, or the number of modes.

Examples include arbitrary subsets of $\{m,\ldots,2m-1\}$ for any
$m\ge2$ and the sets $\{2,\ell\}$ for every odd $\ell\ge3$. The
family includes domains with no reflection or nontrivial rotational
symmetry. For example, take $g=\epsilon(\zeta^2+e^{i\pi/4}\zeta^3)$
with small positive $\epsilon$ and normalize the area. Univalence
follows from $\operatorname{Re} F'>0$ and convexity from the positive
turning of the boundary tangent. To see the lack of symmetry, observe
that $(1-|\zeta|^2)|F'(\zeta)|$ has its unique maximum at zero since
$|g|\le2\epsilon|\zeta|^2$. Disk automorphisms preserve this conformal
radius under change of parametrization, so any symmetry fixes $F(0)$.
The conjugate disk symmetry must then be a rotation or a reflection
about zero. Comparing derivative coefficients rules out a nonidentity
rotation since $\gcd(2,3)=1$. A reflection of the form
$\zeta\mapsto e^{i\alpha}\bar\zeta$ requires
$e^{ij\alpha}b_j=\bar b_j$ for every $j$, impossible here.

The proof concerns this special class. It does not cover general
resonant supports or settle the unrestricted problem at high frequency.

## 1. Convexity forces a joint coefficient inequality

For $J=\varnothing$ the map is affine and the assertion immediate.
Otherwise let $m=\min J$. No two elements are congruent modulo $m$,
since their positive difference would be a sum of copies of $m$.
In particular $|J|\le m$. Write $\mathcal N=1+J$, so that
$$
 G=F-F(0)-a\zeta=\sum_{n\in\mathcal N} a_n\zeta^n,\qquad
 p_n=n|a_n|^2=a^2 |b_{n-1}|^2/n,\qquad \mu=\sum p_n=1-a^2 .
$$
We will use
$$
 \sum_{n\in\mathcal N} (n^3+1)p_n\le1,\qquad 0<\mu\le1/28 .
 \tag{L1}
$$

Indeed $\operatorname{Re}(1+\zeta F''/F')>0$ by convexity, as proved
in [the reciprocal-derivative comparison](inverse.md), §2. Hence
$T=(\zeta F'/a)'=1+\sum_{j\in J}(j+1)b_j\zeta^j$ has no interior
zeros. For $d=\max J$ put $T^*(\zeta)=\zeta^d\overline{T(1/\bar\zeta)}$.
Then $T^*/T$ is analytic on the closed disk after canceling boundary
zeros, and has modulus one on its boundary. Its Taylor coefficient in
degree $d-j$ is exactly $\overline{(j+1)b_j}$. Any other contribution
would require an element $k>j$ of $J$ with $k-j$ a sum of elements of
$J$, by the power series of $1/T$. Parseval now gives
$\sum_{j\in J}(j+1)^2|b_j|^2\le1$. Multiplication by $a^2$ proves (L1).

## 2. Controlling the reciprocal derivative

Set $t=|\zeta|^2$, and denote circular means by $\langle\cdot\rangle$.
The coefficient inequality implies
$$
 |g|^2 \le t^m\sum_{n=m+1}^{2m} n^{-2}\le(25/144)t^m.
$$
The first bound uses the cardinality estimate, and the finite sum
decreases with $m$ since $(2m+1)^{-2}+(2m+2)^{-2}<(m+1)^{-2}$.
Consequently $S=1-a/F'=g/(1+g)$ is analytic on the closed disk.
The angular supports of $g$ and $S-g=-g^2/(1+g)$ are disjoint.
We claim that
$$
 \langle |S|^2\rangle\le
 \sum_{n\in\mathcal N}|b_{n-1}|^2 t^{n-1}(1+\kappa_n t^2),
 \qquad \kappa_3=0.138,\qquad \kappa_{n\ge4}=0.38.
 \tag{L2}
$$
For $m\ge3$ the sum at $m=3$ gives $|g|\le0.362t^{3/2}$, so
$|S-g|^2\le (0.362/0.638)^2t^3 |g|^2$, which suffices.

If $m=2$, then $g=b\zeta^2+c\zeta^{2+h}$ for some odd $h\ge1$,
allowing $c=0$. Let $X=|b|^2t^2$, $Y=|c|^2t^{2+h}$. In this case
$$
 \frac{119}{144}\langle |S-g|^2\rangle
 \le \left\langle |g|^4\operatorname{Re}\frac{1-g}{1+g}\right\rangle
 \le (X+Y)^2+\frac83XY.
$$
For the first inequality, use
$\operatorname{Re}((1-g)/(1+g))=(1-|g|^2)/|1+g|^2$. For the second,
$\langle |g|^4\rangle=(X+Y)^2+2XY$, and $|g|^4$ has frequencies
$0,\pm h,\pm2h$. In $g^k$, $k\ge1$, the possible frequencies are
$2k+\nu h$, $0\le\nu\le k$. Since $h$ is odd the only positive
match is $2h$ with $k=h,\nu=0$. The extra contribution in the
geometric series has absolute value at most $2XY X^{h/2}\le2XY/3$.
Now
$$
 (X+Y)^2+\frac83XY
 \le \frac{119}{144}(9X+16Y)(0.138X+0.38Y).
$$
The difference has positive diagonal coefficients and negative
discriminant. The bound $9X+16Y\le t^2$ proves (L2).

## 3. The comparison at a fixed angle

The [previous theorem](inverse.md) covers $[0,14]$, so assume
$14\le\omega\le784$. Put $q_U=Q_U/\pi$, $v=I_0(z\sqrt t)/I_0(z)$
with $z^2=i\omega$, and $W+iV=e^{i\theta/2}v$ for a fixed real
direction $\theta$. The trial function in (I5) is now
$$
 \psi=d(t)\operatorname{Re} S,\qquad d(t)=P(t)/\omega,
 \qquad W_1=W+P/2,\qquad W_2=W+P ,
$$
where $P$ is a real polynomial of degree at most eight with $P(1)=0$.
The polynomial is fixed on each frequency block and direction of §4.

Use the signed radial kernels of §4 of the previous theorem,
$$
 Z_{ijL}(f,g)=\frac14\int_0^1 t^{L-1}
 \left(\int_0^1 s^{i-1}f(st)\,ds\right)
 \left(\int_0^1 r^{j-1}g(rt)\,dr\right)dt .
$$
They give $Z_{ijL}(t^a,t^b)=1/[4(i+a)(j+b)(L+a+b)]$.
Use the quantities
$$
 \begin{aligned}
 L_n&=\int_0^1(1-nt^{n-1})\operatorname{Re}
               \frac{e^{i\theta}(1-v^2)}{i\omega}\,dt,\\
 A_n&=2nZ_{n,n,n+1}(W_1,W_1),\quad C_n=nZ_{1,n,n+1}(W,W_2),
 \quad B_0=Z_{1,1,2}(W,W),\\
 \Gamma_n&=2n\int_0^1 t^n d'(t)^2(1+\kappa_n t^2)\,dt,\\
 h_n&=L_n-(1-\mu)A_n+\mu(2C_n-B_0)
        +2n\int_0^1 t^{n-1}dV\,dt-\Gamma_n/(1-\mu).
 \end{aligned}
 \tag{L3}
$$
Here $dV$ denotes the product of $d(t)$ and $V(t)$. With
$D=-\Delta$ on the disk with zero trace,
$E(f)=\pi^{-1}\int_B fD^{-1}f$, the calculation (I5)–(I9) gives
$$
 D_\theta:=\operatorname{Re}(e^{i\theta}(q_B-q_\Omega))
 \ge\sum p_n h_n-E(W_2|G'|^2).
 \tag{L4}
$$
Indeed $\pi^{-1}\int_B|\nabla\psi|^2=2\int_0^1 t d'(t)^2
\langle |S|^2\rangle dt$ by harmonicity of $\operatorname{Re}S$,
so (L2) gives the stated $\Gamma_n$ bound. The cubic term in (I9)
vanishes since matching the angular frequencies of $G'$ and
$|G'|^2$ would require one element of $J$ to be the sum of two others.

For $m,n\in\mathcal N$, let $L=m+n$ and
$$
 q_{mn}=\sum_{\substack{p+q=L\\p,q\in\mathcal N}}
 pq\,|Z_{\max(m,p),\max(n,q),L}(W_2,W_2)|.
$$
The monomial computation (D5)–(D6) in
[the coefficient comparison](coupling.md) gives
$E(W_2|G'|^2)\le\sum_{m,n}q_{mn}p_mp_n$. Take absolute values of the
integrated kernels, then use
$2|a_ma_na_pa_q|\le|a_ma_n|^2+|a_pa_q|^2$ and exchange the index
pairs. Only indices in $\mathcal N$ occur. All sums are finite.

For a chosen constant $s\ge0$, the sufficient conditions we verify are
$$
 \tilde h_n:=h_n+s>0,\qquad
 (n^3+1)\tilde h_m+(m^3+1)\tilde h_n>2q_{mn}.
 \tag{L5}
$$
Summing over ordered pairs with weights $p_mp_n/2$ and applying (L1)
gives $D_\theta>-s\mu$. Importantly $h_n$ is concave in $\mu$ and
$q_{mn}$ independent of it, so lower bounds at $0,1/28$ suffice.

### Bounds for the pair tests

Suppose $|W_2|\le K=1.3$ on the entire interval. The number of
possible $p$ is at most $|\mathcal N|\le\min(m,n)-1$, giving
$$
 q_{mn}\le\frac{(\min(m,n)-1)K^2}{4(m+n)}\le\frac{K^2}{8}.
 \tag{L6}
$$
For finer estimates, use the nonnegative diagonal integrals
$B_i^2=i^2 Z_{i,i,i+3}(W_2,W_2)$. If
$i=\max(m,p)$ and $j=\max(n,q)$, then $L\ge i+3,j+3$. By
Cauchy–Schwarz in the outer integral,
$$
 pq\,|Z_{ijL}(W_2,W_2)|\le \frac{pq}{ij} B_i B_j .
 \tag{L7}
$$
Assume $3\le m\le n$. For $m=3$ the support consists only of $3$
and possibly $n$ if $n>3$, or of $3$ and at most one larger index
if $n=3$. This gives $q_{33}=B_3^2$ and
$q_{3n}\le B_3B_n+(3/n)B_n^2$ for $n>3$.
If $m\ge4$, we may sum (L7) over $4\le p\le L-4$. Even when $3$
is in $\mathcal N$, the support then forces $m=n>3$ and the only
admissible pair is $p=q=m$. The verifier uses these bounds through
$n=32$. For $m\le32<n$ it suffices by (L6) to test
$(33^3+1)\tilde h_m>(m-1)K^2/(2(m+33))$.
For $m,n>32$ it tests $2(33^3+1)\inf_{k>32}\tilde h_k>K^2/4$.

## 4. A projection which restricts the phase

Let $\theta_U=-\arg q_U$, $\delta=|q_B|$, and write $[a,b]$ for
one frequency block with $c=(a+b)/2$, $\eta=(b-a)/c\le1/16$,
$\epsilon=(b-a)/(2a)$ and $\theta_*=\theta_B(c)$.
By the spectral representation of §1 of [the preceding theorem](inverse.md),
$\omega\delta(\omega)$ is increasing, $|\theta'_B|\le1/\omega$, and
at any equality of the two moduli we have
$$
 \arcsin(a\delta(a))\le\theta_\Omega\le\arctan(b/5.78),\qquad
 |\theta_B-\theta_*|\le\epsilon .
$$
To improve the lower bound first use (L5) in direction
$\theta_f=\theta_*-0.8$, with $P=0$ and
$s=28(0.04)a\delta(a)/b$. The verifier checks
$0<\theta_f<\arcsin(a\delta(a))$. Thus
$D_{\theta_f}>-0.04\delta(\omega)$.
At equality of moduli, if $\theta_\Omega\le\theta_B-0.08$, then
$u=\theta_B-\theta_f\in[0.8-\epsilon,0.8+\epsilon]$ gives
$$
 D_{\theta_f}\le \delta(\omega)(\cos u-\cos(u-0.08))
 =-2\delta(\omega)\sin(0.04)\sin(u-0.04)<-0.04\delta(\omega).
$$
This proves $\theta_\Omega>\theta_B-0.08$ at any equality.

Now use (L5) with $s=0$ at both
$$
 \theta_-=\theta_*-\epsilon-0.04,\qquad
 \theta_+=\frac{\theta_*+\epsilon+\arctan(b/5.78)}2 .
$$
These lie in $(0,\pi/2)$ and bracket $(\theta_B+\theta_\Omega)/2$
at any equality. Strict positivity at both gives strict positivity
throughout the intervening arc by positive linear combination, whereas
at equality the projection at the mean angle is zero. This excludes
every equality on $[14,784]$, proving the theorem by continuity from 14.

## 5. High angular indices

For a block and direction set $N=128$, and write
$$
 L_\infty=\int_0^1\operatorname{Re}\frac{e^{i\theta}(1-v^2)}{i\omega}\,dt,
 \qquad h_\infty=L_\infty-\mu B_0,\qquad
 T=\sup_{0\le t\le1}t^{N/4}|P'(t)|/a .
$$
Here $h_\infty$ is an auxiliary quantity. For $n>N$ the certificate
uses
$$
 h_n\ge h_\infty-
 \frac{2\sqrt2}{(2n+1)\sqrt a}-\frac{K^2}{2n(n+1)}
 -\frac{\mu K}{2(n+1)}-\frac{2T}{n-N/4+1}
 -\frac{4T^2(1+0.38)}{1-1/28}.
 \tag{L8}
$$

To see the first loss, $|v|\le1$ by subharmonicity of its squared
modulus. We also have $|\partial_r v|\le\sqrt{2\omega}$ for
$r=\sqrt t$. Indeed for $x=\omega r^2>0$ the radial equation gives
$$
 \partial_r v(r^2)=\frac{i\omega r}{2}v(r^2)
 \mathbb E\frac{\lambda}{\lambda+ix},
$$
where the expectation uses the spectral probability law of the unit
disk. This follows by scaling the solution with boundary value one
on the disk of radius $r$, then taking its average. The expectation
has absolute value at most
$$
 \sqrt2\,\mathbb E\frac{\lambda}{\lambda+x}
 =\frac{2\sqrt2\,I_1(\sqrt x)}{\sqrt x I_0(\sqrt x)}
 \le\frac{2\sqrt2}{\sqrt x},
$$
using the positive real disk solution and the integral formulas for
$I_0,I_1$. Thus $|1-v^2|\le2\sqrt{2\omega}(1-\sqrt t)$, and integration
against $nt^{n-1}$ proves the first loss. Next $|W|,|V|\le1$,
$|W_1|\le K$ since $W_1=(W+W_2)/2$. Bounding each kernel by absolute
values gives the losses for $A_n$ and $2\mu C_n$. Use
$|d(t)|\le T\int_t^1 s^{-N/4}ds$ and reverse integration to get the
fourth loss. Finally $\Gamma_n\le2nT^2(1+0.38)/(n-N/2+1)$ proves
the last one. The right side of (L8) is bounded below using $n=N+1$
and $\mu\le1/28$.

## 6. Certificate details

The standalone verifier [verify_lowmodes.py](verify_lowmodes.py) subdivides each of
$[14,28],[28,56],[56,112],[112,224],[224,448]$ into 12 geometric
blocks and $[448,784]$ into 11 geometric blocks. The exact endpoints
are $a_0(b_0/a_0)^{k/l}$ with $l$ the stated count. All three directions
are fixed on each block. At the last two directions the polynomial
$P$ is chosen by solving the linear stationary equations for the
quadratic $h_3-\mu B_3^2$ at $\mu=1/28,\omega=c$, using the basis
$t^j-1$, $1\le j\le8$. Coefficients in this basis are rounded to
multiples of $10^{-12}$ and used as exact rationals. The choice is
only a heuristic. All inequalities are checked for the selected
polynomial, independently of optimality.

### Uniform interpolation in frequency

At each real $t\in[0,1]$ the function $W_2$ and the scalar
quantities $h_n$, $h_\infty$, $B_i^2$ used in the tests have analytic
continuations to $|\xi-c|\le c/2$ with absolute value at most $10^9$.
Here and below $P$ and the direction are kept fixed. For details, use
$v_\pm=1\mp i\xi(D\pm i\xi)^{-1}1$ in place of $v,\bar v$, and take
the corresponding half sum and difference for real and imaginary
parts, including conjugate phase factors. For instance the real part
in $L_n$ continues as
$$
 \frac{e^{i\theta}(1-v_+^2)-e^{-i\theta}(1-v_-^2)}{2i\xi}.
$$
The continuations are regular since $\operatorname{Re}\xi>0$.
With disk area measure divided by $\pi$, $\|v_\pm\|_2\le2$ since
$|\lambda\pm i\xi|\ge|\lambda\pm ic|-c/2\ge\lambda/2$.
For any radial source $f=f(t)$,
$$
 |D^{-1}f(t)|\le\frac14\int_0^1\log(1/s)|f(s)|\,ds
 \le\frac{\sqrt2}{4}\|f\|_2
$$
by integration of the radial equation. Thus $v_\pm=1\mp i\xi D^{-1}v_\pm$
has absolute value at most $1+1176/\sqrt2<833$. The verifier checks
$\|P\|_\infty<10$ via Bernstein coefficients. Markov's polynomial
inequality gives $\|P'\|_\infty\le1280$. Hence all weights have
absolute value below 850, $|d|\le10/7$, $|d'|\le1280/7$, since
$|\xi|\ge7$. Substitution into (L3), using
$|Z_{ijL}(f,g)|\le\|f\|_\infty\|g\|_\infty/(4ijL)$, gives the
claimed common bound.

For any such scalar function use the degree $F=14$ interpolant on
equally spaced nodes $a+(b-a)k/F$, $0\le k\le F$. By the Cauchy
integral remainder on the indicated circle the error is at most
$$
 \frac{10^9}{1-\eta}
 \left(\frac{2\eta}{1-\eta}\right)^{F+1}
 \frac{F!}{F^{F+1}},\qquad \eta=\frac{b-a}{c}\le\frac1{16}.
 \tag{L9}
$$
Indeed, on the subinterval between nodes $j,j+1$ the product of
distances to all nodes is at most
$((b-a)/F)^{F+1}(j+1)!(F-j)!\le((b-a)/F)^{F+1}F!$.
The distance from any point of the contour to the interval is at
least $(1-\eta)c/2$. These two bounds give (L9).

### Node calculations

Write $H_j(s)=\sum_{l\ge0}(s/4)^l j!/(l!(l+j)!)$. The disk response
is $q_B=H_2(i\omega)/(8H_0(i\omega))$. All such series are truncated
at degree 60, with remainder bounded by
$196^{61}/((61!)^2(1-196/62^2))<10^{-27}$. Disk responses include
this error in both numerator and denominator. For computing radial
weights the verifier encloses the denominator with the same error,
checks $|H_0(i\omega)|>1$, and uses the polynomial
$$
 W(t)+iV(t)\ \simeq\ \sum_{l=0}^{60}
 X\frac{(i\omega/4)^l}{(l!)^2}t^l,\qquad
 X=e^{i\theta/2}/H_0(i\omega).
$$
This gives absolute errors below $10^{-27}$ on the entire radial
interval. In $L_n$ the weight on $nt^{n-1}-1$ is
$\operatorname{Im}((W+iV)^2)/\omega$ since the constant term in the
integrand cancels. In $L_\infty$ the constant
$\sin(\theta)/\omega$ must be retained. The verifier evaluates
$L_\infty$ by using the monomial multiplier $1-1/(l+1)$ in place
of $n/(n+l)-1/(l+1)$ on the coefficients of the squared series.
This uses the value at $t=1$ of the truncated series and thus incurs
at most another squared-series error. For each of $h_n,h_\infty$,
$B_i^2,W_2$ the total error at nodes is below $10^{-24}$ by the
product rule for differences, since $|v|\le1$, $\|P\|_\infty<10$,
$\omega\ge14$, and the kernels have the stated norm bounds.

For implementation, the matrix rows for $Z$ collect the products
of coefficients $W_a W_b$ by $a+b$, using
$$
 W_a W_b=\frac{(\omega/4)^{a+b}}{2(a!b!)^2}
 \big(\operatorname{Re}(i^{a+b}X^2)+
 |X|^2\operatorname{Re}(i^{a-b})\big).
$$
Terms in $W_aP_b$, $P_aP_b$ are included with the exact monomial
kernel. The remaining rows integrate $VP/\omega$ and $(P'/\omega)^2$
by ordinary polynomial multiplication and the moments in (L3).

The inverse of the degree 14 Bernstein evaluation matrix converts
node values into coefficients on the block. Its maximum absolute row
sum is checked below $10^{10}$. Consequently (L9) plus propagated
node errors is below $10^{-9}$, the uniform allowance used in the
tests. For $W_2$ the same interpolation is applied for each $t$,
with the resulting radial polynomials bounded in the degree 100
Bernstein basis, giving the required uniform bound $K$. The
degree 100 basis also bounds $P$ and $t^{N/4}P'/a$ directly.
For the scalar tests take the minimum coefficient minus the allowance
for lower bounds, or the maximum plus the allowance for upper bounds.
Using Arb at 176 bits, the verifier checks (L5) by (L6)–(L8) on all
71 blocks. See the recorded output [verify_lowmodes-output.txt](verify_lowmodes-output.txt).

~~~sh
python -I -B verify_lowmodes.py
~~~
