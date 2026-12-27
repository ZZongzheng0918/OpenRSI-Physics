# A reciprocal-derivative test and a comparison through frequency 14

Zongzheng Zhang, Tsinghua University  
Research supplement for [Physics Commons PC-90962](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90962)

**Theorem.** Suppose $\Omega\subset\mathbb R^2$ is bounded, open and convex,
with area $\pi$. Put $Q_\Omega=\int_\Omega u$ for the zero-trace solution
of $(-\Delta+i\omega)u=1$. For the unit disk $B$,
$$
        |Q_\Omega|<|Q_B|\qquad(0\le\omega\le14)
$$
unless $\Omega$ is a translate of $B$. The proof includes an interval
certificate. The comparison above this frequency remains open in general.

The [preceding comparison](coupling.md) proves the result through
$\omega=10$. The [translated-hull inequalities](heat_extra.md) prove it
at every frequency if $r=P(\Omega)/(2\pi)\ge1.06$. In what follows
$10\le\omega\le14$ and $1\le r<1.06$. We separate the shapes at
$r=1.038$. The spectral part also restricts the possible phase at equal
moduli. This allows a second comparison, using a real test function made
from the reciprocal derivative of the conformal map. The triangular
estimate of [the preceding comparison](coupling.md) controls the resulting
interactions between all angular modes.

## 1. A spectral comparison and an angle bound

Set $q_\Omega=Q_\Omega/\pi$, $\theta_\Omega=-\arg q_\Omega$,
$\delta=|q_B|$. With the spectral probability law of §2 of the preceding
comparison, $q_\Omega=\mathbb E(\lambda+i\omega)^{-1}$. By Faber–Krahn
and the disk root estimate there, $\lambda\ge5.78$ on the support.
Write $\tau=0.9988$.

**Finite tests.** At each integer frequency $w=10,11,12,13,14$ the
[verifier](verify_inverse.py) proves the following bounds. In the first
line the five pairs $(\alpha,\epsilon)$ are shown below. The second
line applies to the whole range $1\le r<1.06$.
$$
 \begin{aligned}
 \operatorname{Re}(e^{i\alpha}q_\Omega(w))
 &<\tau\delta(w)\cos\epsilon
                         &&(1.038\le r<1.06),\\
 \operatorname{Re}(e^{0.58i}q_\Omega(w))
 &<\operatorname{Re}(e^{0.665i}q_B(w))-0.0004
                         &&(1\le r<1.06).
 \end{aligned}                                                   \tag{I1}
$$

| $\alpha$ | 0.65 | 0.93 | 1.04 | 1.09 | 1.14 |
|---|---:|---:|---:|---:|---:|
| $\epsilon$ | 0.25 | 0.10 | 0.03 | 0.03 | 0.05 |

Here are the exact certificate conventions. A row in
[inverse.json](inverse.json) gives $w$, $100\alpha$, and a list of
triples consisting of a kernel name, $10^4t$, and a positive integer
$10^{12}d$. The kernels $L,G_0,G_1,J$ are those of (E1), with
argument $t\lambda$. The kernel named T is $1/\lambda$, with upper
expectation $1/8$ by (C6). For the other expectation bounds use (E1)
with $z=r\sqrt t$. In the negative linear terms and in
$1-2.25675z+1.387z^2$ substitute the lower endpoint of the relevant
$r$ range. The latter polynomial decreases throughout the range used,
since $t\le0.14$. In the positive tails $T(z),T(2z),U(z)$ of (E1)
substitute $r=1.06$ by monotonicity. The square $(z/r)^2$ is simply $t$.
Denote the resulting upper bounds by $b_j$ for the kernels $f_j$.

For each row let $A$ be the desired right side of (I1) and let
$b=A-10^{-8}-\sum_j d_j b_j$. The test is
$$
        b+\sum_j d_j f_j(\lambda)
              >\operatorname{Re}\frac{e^{i\alpha}}{\lambda+iw}
                    \qquad(\lambda\ge5.78).                     \tag{I2}
$$
Taking expectations gives (I1). To verify (I2) on $[5.78,131072]$,
bisect until the gap at the midpoint exceeds the radius times an
upper bound on its absolute derivative throughout the interval.
Above $131072$ each exponential kernel has absolute value below
$10^{-20}$ since $t\ge0.0005$ for those terms and
$(1+u+2u^2)e^{-u}<10^{-20}$ for $u\ge65$. The T term is nonnegative.
The verifier checks $b>1/131072+10^{-20}\sum_j d_j$.

**Extending the first comparison.** The energy identity and
Cauchy–Schwarz give $\sin\theta_\Omega\ge w|q_\Omega|$ and
$\theta_\Omega\le\arctan(w/5.78)$. Also $w\delta(w)$ increases,
by the positive spectral representation in §2 of the preceding
comparison. If $|q_\Omega(w)|\ge\tau\delta(w)$, then
$0.65<\theta_\Omega<1.19$, using the checks at 10 and 14. The five
intervals $[\alpha-\epsilon,\alpha+\epsilon]$ cover this range, so
the first line of (I1) implies $|q_\Omega(w)|<\tau\delta(w)$ at every
integer node for $r\ge1.038$.

For interpolation set $x=w^2$ and $S_\Omega(x)=(x+33)|q_\Omega(\sqrt x)|^2$.
The representation in §2 of the preceding comparison writes this as
an average of $(x+33)/(x+\lambda^2)$ against a probability measure
independent of $x$. The second derivative of that fraction is
$-2(\lambda^2-33)/(x+\lambda^2)^3$. Maximizing $v/(1+v)^3$ for
$v\ge0$ gives
$$
       -\frac{8}{27(x+33)^2}\le S_\Omega''(x)\le0 .
$$
Thus on $[w^2,(w+1)^2]$ the difference $S_\Omega-S_B$ exceeds its
linear interpolant by at most $(2w+1)^2/(27(w^2+33)^2)$. At both
endpoints the verifier checks
$$
          (1-\tau^2)S_B(x)>\frac{(2w+1)^2}{27(w^2+33)^2}.
$$
This proves strict comparison throughout $[10,14]$ if $r\ge1.038$.

**Extending the second comparison.** In the original variable $w$,
each $q$ has second derivative of absolute value at most
$2/(w^2+33)^{3/2}$ by spectral expansion. Thus interpolating the
difference of the two projections in the second line of (I1) costs
at most $1/(2\cdot133^{3/2})<0.0004$. At any equality of moduli
$\theta_\Omega>0.65$, so comparison of cosines gives
$$
                  \theta_\Omega>\theta_B-0.085 .                \tag{I3}
$$
Indeed if $\theta_B-0.085\le0.65$ the assertion is immediate.
Otherwise both angles being compared after rotation are between zero
and $\pi/2$.

## 2. A conformal coefficient constraint from perimeter

Use the normalization of [the conformal comparison](conformal.md),
$$
 F(\zeta)=a_0+a\zeta+G(\zeta),\qquad a>0,\qquad
 G=\sum_{n\ge3}a_n\zeta^n,\qquad
 p_n=n|a_n|^2,\qquad \mu=\sum_{n\ge3}p_n=1-a^2 .
$$
We claim that $r<1.038$ forces $\mu<0.154$.

We first recall the convex mapping inequality
$\operatorname{Re}(1+\zeta F''/F')>0$ in the open disk. To see it,
the function
$$
 F^{-1}\!\left(\frac{F(e^{i\epsilon}\zeta)+F(e^{-i\epsilon}\zeta)}2\right)
$$
maps the disk into itself by convexity and fixes zero. Expand to
second order in $\epsilon$ in the Schwarz lemma to obtain
nonnegativity. Strict positivity follows from the minimum principle.
In particular all interior concentric circles have convex images in
the sense that they bound convex sets, by the derivative of the
tangent angle and its total increase of $2\pi$.

Let $f=\sqrt{F'}=\sum_{j\ge0}f_j\zeta^j$, choosing $f_0=\sqrt a$.
Then $f_1=0$ and $\sum|f_j|^2=r$. Indeed for $0<s<1$ the mean
of $|f(se^{i\alpha})|^2$ equals $P(F(sB))/(2\pi s)$, and the
perimeters converge by convex exhaustion. From the area identity
for $f^2=F'$ we have
$$
 r^2-1=\sum_{k\ge2}\sum_{j=0}^k
   \left|f_j f_{k-j}-\frac{\sum_{l=0}^k f_l f_{k-l}}{k+1}\right|^2 .
$$
Indeed each inner sum is the sum of squared moduli minus the squared
modulus of the sum divided by $k+1$. Put $X=|f_2|^2$. The contribution
of $k=2$ is $2aX/3$. For $k\ge3$ retain the entries $0,1,k-1,k$
and minimize over their common center to get at least $a|f_k|^2$.
For $k=4$ the exact expression, with $y=f_0 f_4$, $v=f_2^2$, is
$$
        2|y|^2+|v|^2-|2y+v|^2/5
        \ge (2/3)|y|^2+|v|^2/2 ,
$$
by completion of the square. Consequently
$$
 r^2-1\ge a(r-a)-aX/3,\qquad
 r^2-1\ge (2/3)a(r-a)+X^2/2 .                                 \tag{I4}
$$
The inradius is at least $\pi/P(\Omega)=1/(2r)$ by integration of
the perimeters of the inner parallel sets, which are at most $P(\Omega)$.
Thus $a>0.48$ by the normalization. If $a\le0.92$, use the first
inequality for $X\le0.101$ and the second for $X\ge0.101$.
In each case the resulting right side minus $r^2-1$ is decreasing
in $r$ and concave in $a$. At $r=1.038$ and both $a=0.48,0.92$
it is strictly positive by substitution. This contradiction gives
$\mu<1-0.92^2=0.1536$.

## 3. A test function for arbitrary mixtures of modes

Use the disk notation of (C1)–(C4) and (D4),
$$
 \begin{gathered}
 D=-\Delta,\quad [h]=\pi^{-1}\int_B h,\quad E(h)=[hD^{-1}h],\\
 U=2\operatorname{Re}G',\quad R=|G'|^2,\quad
 \rho=|F'|^2=1+H,\qquad H=aU+R-\mu .
 \end{gathered}
$$
Here $t=|\zeta|^2$, $z^2=i\omega$, $v=I_0(z\sqrt t)/I_0(z)$,
$W+iV=e^{i\theta/2}v$ and $w=u_\Omega\circ F-u_B$.
Use the variational inequality (P1) from
[the phase correction](phase.md). For every real zero-trace test $\psi$,
$$
 \operatorname{Re}(e^{i\theta}[vHw])
 \le E(WH+\omega\rho\psi)-2[VH\psi]+[|\nabla\psi|^2].          \tag{I5}
$$
We will preserve the same angular products as in (D4) while adjusting
their radial weights.

Define the analytic function
$$
 S=1-\frac{a}{F'},\qquad S(\zeta)=O(\zeta^2).
$$
Then $|S(\zeta)|\le|\zeta|^2=t$. In fact if $|S|$ first reaches one
at $\zeta_0$, then $\zeta_0 S'(\zeta_0)/S(\zeta_0)$ is real and at
least two. Its imaginary part vanishes by angular maximality, and
the real bound follows by applying Schwarz twice on that smaller
disk and differentiating radially at contact from the inside.
But $S\ne1$ there, and
$$
 \operatorname{Re}\!\left(1+\frac{\zeta_0 F''}{F'}\right)
 =\operatorname{Re}\!\left(1+\frac{\zeta_0 S'}{1-S}\right)\le0 ,
$$
contradicting §2. The claimed bound follows by Schwarz on $B$.

Choose
$$
 d(t)=-\frac{(1-t)^2}{40},\qquad
 \psi=d(t)\operatorname{Re}S,\qquad
 W_1=W+\omega d/2,\qquad W_2=W+\omega d .
$$
The identity $\rho\operatorname{Re}S=\rho-a\operatorname{Re}F'
=aU/2+R$ gives
$$
 WH+\omega\rho\psi=a W_1 U+W_2 R-\mu W,\qquad
 [VH\psi]=[V d R].                                             \tag{I6}
$$
The second equality uses the zero angular means of $U$ and $S$.
Since $\operatorname{Re}S$ is harmonic,
$$
 \begin{gathered}
 [|\nabla\psi|^2]=[|\nabla d|^2(\operatorname{Re}S)^2]
                =2[t\,d'(t)^2 |S|^2]
                \le\sum_{n\ge3}\frac{p_n}{1-\mu}\,\Gamma_n,\\
 \Gamma_n=\frac n{200}\left(\frac1{n+1}-\frac2{n+3}
                                      +\frac1{n+5}\right).
 \end{gathered}\tag{I7}
$$
For the first equality apply integration by parts to smooth dilates
$S(s\zeta)$, $s<1$. The same identity for their differences shows
convergence of the trial functions in $H^1_0$ by dominated convergence.
The second equality uses the equality of mean squares of real and
imaginary parts on circles. The bound uses
$S=G'(1-S)/a$, hence $|S|\le |G'|(1+t)/a$, followed by angular
integration and $\int_0^1 t^n(1-t^2)^2dt$.

Use the positive bilinear kernels of (C3), writing $A_n(f,g)$ or
$C_n(f,g)$ with the two functions in the two integral positions
in their displayed order. Write $A_n(f)=A_n(f,f)$ and
$B_0=C_1(W,W)$. Replace the $h_n$ in (D4) by
$$
 \begin{aligned}
 h_n={}&L_n-(1-\mu)A_n(W_1)+\mu(2C_n(W,W_2)-B_0)\\
       &+2n\int_0^1 t^{n-1}d(t)V(t)\,dt-\Gamma_n/(1-\mu),\\
 h_\infty={}&L_\infty-\mu B_0 .
 \end{aligned}                                                   \tag{I8}
$$
Adding (C1) and (I5)–(I7), with angular orthogonality, now gives
$$
 \operatorname{Re}\!\left(e^{i\theta}(q_B-q_\Omega)\right)
 \ge\sum_{n\ge3}p_n h_n-E(W_2 R)-2a[W_1 U D^{-1}(W_2R)] .        \tag{I9}
$$
The two different weights in $C_n$ occur because the term $-\mu W$
in (I6) keeps its original weight.

## 4. Explicit bounds for products of signed weights

For each frequency band $[a_0,b_0]$ use the following polynomial
$P_2(t)=p_0+p_1t+p_2t^2$, with $P_1=P_2+b_0(1-t)^2/80$.
Here $p_0,p_1,p_2$ are used only in this polynomial.

| Band | $1000p_0$ | $1000p_1$ | $1000p_2$ |
|---|---:|---:|---:|
| $[10,12]$ | -113 | 1695 | -670 |
| $[12,13]$ | -252 | 1902 | -750 |
| $[13,13.5]$ | -312 | 1988 | -780 |
| $[13.5,14]$ | -342 | 2028 | -790 |

The checks of §5 give $1.25t-0.43\le W_2\le P_2$ at each test
direction. The same lower bound holds for $W_1$ and $W_1\le P_1$.
The two polynomials are increasing and agree at one. Thus $W_j,P_j$
all have absolute value at most $\sqrt c=P_2(1)<1$.

The weights can change sign in the interior. For positive $i,j,L$
write
$$
 Z_{ijL}(f,g)=\frac14\int_0^1 t^{L-1}
   \left(\int_0^1 s^{i-1}f(st)\,ds\right)
   \left(\int_0^1 u^{j-1}g(ut)\,du\right)dt .
$$
For polynomials this gives exactly the denominator
$4(i+\alpha)(j+\beta)(L+\alpha+\beta)$ in §4 of the preceding
comparison. The same integral formula for the angular Green pairings
there follows for continuous weights by uniform approximation.
For $i,j\ge3$ and $L\ge6$ we have
$$
 |Z_{ijL}(W_k,W_2)|\le
 Z_{ijL}(P_k,P_2)+\frac{0.46^{L+1}}{2ij(L+1)},\qquad k=1,2.   \tag{I10}
$$
Indeed for $t\ge0.46$ each inner integral with index $i$ is at least
$(1.25t\,i/(i+1)-0.43)/i\ge0$, and similarly for $j$. On that
interval both integrals can be increased to the polynomial bounds.
For $0\le t\le0.46$ all four weights $W_1,W_2,P_1,P_2$ have absolute
value at most $0.60$. Indeed their common lower bound is at least
$-0.43$, and substitution at $0.46$ in each increasing upper polynomial
gives at most $0.569$. Thus the absolute values of the two products
of inner integrals, one using the actual weights and one using the
polynomials, sum to at most $0.72/(ij)$ there. The resulting correction
is bounded by
$$
 \frac{0.72\cdot0.46^L}{4ijL}
     \le\frac{0.46^{L+1}}{2ij(L+1)}\qquad(L\ge6).
$$
This proves (I10) with the allowance used in the verifier.

Use the inequalities (D6) for the last two terms of (I9), with
$W_2$ on $R$ and $W_1$ on $U$. In (D5) replace each $Z$ in the
fourth degree row by the right side of (I10) with $k=2$. In the
third degree row use $k=1$, keeping the $W_1$ index first. This
follows from exactly the monomial pairing in (D5), taking absolute
values of the integrated kernels before applying the coefficient
inequality there. For $\max(m,n)>30$ use (D7) by absolute domination
with the constant $\sqrt c$ on both factors. The same constant
bound for the cubic coefficient is valid for every pair.

The triangular proof (D8)–(D9) now applies with $N=90$, $b_l=1/250$
for $l>N$, and the same positive remainder $10^{-6}$. Its finite
tests use 32 equal intervals in $[0,0.154]$. Although $h_n$ now
includes $-\Gamma_n/(1-\mu)$, it is concave in $\mu$, so the chord
between the endpoint lower bounds still gives a lower bound at
every intermediate point. In the tail use
$$
       h_n\ge h_\infty-0.60/n\qquad(n\ge91).
$$
Indeed the combined losses in $L_n$ and $A_n$ are at most $1/(2n)$
as in (C10). The $C_n$ loss is at most $0.154/(2(n+1))$ by absolute
values. The integral with $dV$ costs at most $0.1/((n+1)(n+2))$,
and the gradient costs at most $0.04/(0.846(n+1)(n+2))$ by
$(1-t^2)^2\le4(1-t)^2$ in (I7). This suffices for the stated bound.
Consequently (I9) is at least $10^{-6}\mu$ at both tested directions.

## 5. Directions, interpolation and verification

Split the bands in §4 into blocks $[a_0',b_0']$ of width $1/32$.
Let $\theta_*$ be the disk phase at the midpoint, and put
$\epsilon=(b_0'-a_0')/(2a_0')$. On each block test the two fixed
angles
$$
       \theta_*-\epsilon-0.085/2,\qquad
       (\theta_*+\epsilon+\arctan(b_0'/5.78))/2 .
$$
Since $|\theta_B'|\le1/\omega$, they enclose
$(\theta_B+\theta_\Omega)/2$ at any equality, by (I3) and the spectral
angle bound. They are in $(0,\pi/2)$. Strict positivity in (I9) at
both angles therefore rules out equality by the direction argument of
(C8). Strict comparison at 10 and continuity prove the theorem.

For clarity, the following are the remaining details of the finite tests.

* The matrices of the preceding comparison give $L_n,A_n(W),C_n(W,W)$.
  Write $P=(1-t)^2$, $W(t)=\sum W_i t^i$, $V(t)=\sum V_i t^i$
  for the polynomial evaluations. The extra rows compute
  $A_n(W,P)$ and $C_n(W,P)$ by the same formulas with the second
  coefficient replaced by $P_j$. Thus
  $A_n(W_1)=A_n(W)-\omega A_n(W,P)/40+(\omega/80)^2A_n(P)$ and
  $C_n(W,W_2)=C_n(W,W)-\omega C_n(W,P)/40$.
  The $V$ row has coefficient
  $-n/(10(n+i)(n+i+1)(n+i+2))$ on $V_i$.
* The degree ten numerator error is below
  $3.5^{11}/((11!)^2(1-3.5/12^2))<10^{-9}$. The exact complex
  weight before truncation has modulus at most one, and the common
  denominator has modulus at least one. Thus the errors in $W,V$
  are below $10^{-9}$. In the squared numerator formula for $L_n$
  the error is below $2\cdot10^{-9}$ after division by $\omega\ge10$
  and integration against $1-nt^{n-1}$. Each product of two weights
  in a quadratic kernel changes by less than $3\cdot10^{-9}$.
  The program uses the common allowance $10^{-7}$ for both the
  envelopes and (I8). The disk quantities use the degree 32 enclosure
  of §6 of the conformal comparison.
* At fixed direction the bounds on $v$ and its frequency derivatives
  in §6 of the preceding comparison give $|\partial_\omega W_j|\le0.275$
  and $|\partial_\omega^2 W_j|\le1/8$. Hence the interpolation cost
  for the envelope checks is $1/65536$. The program checks at the
  two frequency endpoints that the degree 64 Bernstein coefficients
  of both polynomial differences exceed this cost plus the series
  allowance. With the resulting uniform bounds on $W_j$, the second
  derivatives of the quadratic kernels in (I8) are bounded by
  $2(0.275^2+1/8)$ times their values on the constant weights one.
  Also $|L_n''|\le1/4$ and the $dV$ term has second derivative bounded
  by $1/160$. Thus $|h_n''|\le1/2$ for every index used, including
  $\infty$. The interpolation allowance for $h_n$ is $1/16384$.
  The code takes the minimum over the whole band before checking (D8).

Run the verifier with Python and python-flint 0.9.0 in the same directory
as the conformal and coupling verifiers. It uses Arb at 112-bit working
precision and the integer rows in [inverse.json](inverse.json). The
[recorded output](verify_inverse-output.txt) includes the spectral,
frequency and mode tests. The optional search (ancillary file `search_inverse.py` omitted)
uses floating-point linear programming to generate candidate rows.
No result of the optimization is needed beyond the independently
checked integers.

~~~sh
python -I -B verify_inverse.py
~~~
