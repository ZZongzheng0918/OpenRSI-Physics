# A finite condition on the lowest modes of a possible maximizer

Zongzheng Zhang, Tsinghua University  
Joint application of the resonance and shape estimates for [PC-90962](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605)

Let $\Omega$ be a bounded open convex section of area $\pi$, $B$ the
unit disk, and $Q_\Omega$ the integral of the Dirichlet solution of
$(-\Delta+i\omega)u=1$. Set $d=P(\Omega)/(2\pi)-1$. Use a Riemann
map $F$ with $F'(0)=a>0$ and $F''(0)=0$. Such a map exists by
the maximum conformal radius normalization in [the conformal note](conformal.md).
Write
$$
 \log(F'/a)=\sum_{j\ge2} L_j\zeta^j,\qquad
 R(\zeta)=\frac{F(\zeta)-F(0)}{\zeta F'(\zeta)}
            =1+\sum_{j\ge2}R_j\zeta^j .
$$

**Theorem.** For a nondisk, each of the following alone suffices
for $|Q_\Omega|<|Q_B|$ at **every frequency**.
$$
 d\le 2\cdot10^{-9},\qquad
 \sum_{j=2}^{499}|L_j|\le 5\cdot10^{-5},\qquad
 \sum_{j=2}^{499}|R_j|\le 3.3\cdot10^{-5}.                          \tag{H1}
$$
The two finite coefficient criteria allow every low coefficient to
be nonzero and every resonance compatible with convexity.
For a hypothetical nondisk maximizer, the extra rotation null mode
$V_{\rm rot}$ of (S12) in [the shape variation note](secondvariation.md)
must therefore satisfy
$$
           \sum_{j=2}^{499}|(V_{\rm rot})_j|>1.65\cdot10^{-5} .     \tag{H2}
$$
Here the Fourier coefficients are normalized by the angular average.
In fact some index between 2 and 449 must also be present by (G3)
of [the gap estimate](gapbounds.md) and (S12). These conclusions
apply with or without straight sides. They do not by themselves
rule out the extra null mode.

## 1. Removing the loss for intermediate values of $k$

Write $k=\sqrt\omega$. We upgrade the graph test (R2) of
[the sharper radial extension](sharper.md) by taking $\tau=1$ for
every $k\ge28$. For $28\le k\le128$ the lower constant in (W3)
of [the explicit window proof](explicitwindow.md) can be replaced
by $0.205$. Indeed for $m>200$, $|D_1|\le k+4.1\le132.1$ and
$|A-1|\le0.048$. By (7) of [the stability proof](proof.md),
$$
 |D_m-D_1|\le m+k^2/(2m+2)+132.1<1.87m .
$$
Thus $\operatorname{Re}(A(D_m-D_1))\ge m-132.1-0.048\cdot1.87m
>0.205 m$.

For $2\le m\le200$ run the additional check [verify_bridge.py](verify_bridge.py)
using Python 3.10 or later with assertions enabled.

    python -I -B verify_bridge.py

The output [verify_bridge-output.txt](verify_bridge-output.txt) covers 62,400 closed intervals
of width $1/4$ in $\omega$. Use exactly the complex disks of §4
of the stability proof with starting index 256 in
[the recurrence](verify_hessian.py). In the following description
all entries are rescaled to ordinary units. Suppose $D_1,D_2,D_m$
are enclosed by centers $x+iy,a_2+ib,f+ig$ and radii $r,t,h$.
Put $X=x+1,Y=y,U=a_2+2,V=b$ and
$$
 e=r(U+V)+t(X+Y)+rt,\qquad
 l=UX+VY-e,\qquad u=|VX-UY|+e .
$$
The center components in $X,Y,U,V$ and $l$ are positive by the tests.
We have
$$
  \operatorname{Re}(A(D_m-D_1))\ge
  \frac{l(f-x-h-r)-u(|g-y|+h+r)}{(X+r)^2+(Y+r)^2}.
$$
This follows by multiplying the numerator of $A$ by the conjugate
of its denominator and using the triangle inequality. The script
checks $f-x-h-r>0$ and the positive lower bound on the right
exceeds $0.205m^2/(k_0+m)$, with $k_0$ the integer part of the
square root of the left frequency endpoint. It uses integer arithmetic
on multiples of $10^{-15}$, with the scale restored in the final
cross multiplication.

Now take $\tau=1$ throughout (R2)–(R4) for $28\le k\le128$.
The proof there gives $|R'|\le(0.052\cdot7+20\sigma)N/0.91
<0.401N$, with $\sigma\le0.00072^2$. Thus $Z=1-Q_\Omega/Q_B$
has real part at least $0.009N$ and modulus at most $11N$.
Since $0<N<10^{-5}$ for a nondisk satisfying the graph bounds,
$2\operatorname{Re} Z-|Z|^2>0$. For larger $k$ the original
graph test already uses $\tau=1$.

For $k\le28$, a graph satisfying (R2) with $\tau=1$ has
$$
 d\le\langle f\rangle+\frac{\|f'\|_\infty^2}{2(1-\|f\|_\infty)}
      <0.000026 ,
$$
by the length formula and $\langle f\rangle\le0$ by area. Hence
$\omega d<0.05$ and (G5) with its perimeter corollary applies.
Thus the graph test with $\tau=1$ works at all frequencies.
The centering proof in §3 of the sharper radial extension gives
the first claim of (H1).

## 2. Allowing all the low coefficients to be nonzero

Put $p=500$, $u=5\cdot10^{-5}$ and assume $\sum_{2\le j<p}|L_j|\le u$.
Write $P=\sum_{2\le j<p}L_j\zeta^j$ and $c=\sum_{2\le j<p}j|L_j|
\le0.025$. Convexity gives $\operatorname{Re}(1+\zeta F''/F')>0$.
Define an analytic function $H$ by
$$
          H=\exp\left(\frac{\log(F'/a)-P}{1+c}\right).
$$
It satisfies $H=1+O(\zeta^p)$ and
$$
 \operatorname{Re}(1+\zeta H'/H)
   =\frac{\operatorname{Re}(1+\zeta F''/F'+c-\zeta P')}{1+c}>0 .
$$
The first-contact argument of §7 of [the earlier gap estimate](gaps.md)
therefore gives $H=(1-\chi)^{-2/p}$ with $|\chi|\le|\zeta|^p$.
Equivalently
$$
          F'/a=e^P(1-\chi)^{-\alpha},\qquad
                 \alpha=2(1+c)/p\le0.0041 .                      \tag{H3}
$$
This operation subtracts the prescribed low coefficients while
retaining positivity of the real part in the convexity test.

Translate to $F(0)=0$. Using radial integration as in §4 of the
gap estimate, and $\operatorname{Re}(1-\chi)>0$, we get
$$
 \begin{aligned}
 |\arg F'|&\le u+\alpha\pi/2,\\
 \left|\frac{F(\zeta)}{a\zeta}-1\right|
 &\le e^u-1+
          e^u\frac{\alpha e^\alpha}{p}
               \left(1+\frac1{1-\alpha}\right)<0.00007 .
 \end{aligned}
$$
Indeed the positive binomial coefficients after the constant
are bounded by $\alpha e^\alpha j^{-1+\alpha}$, and integration
of the $j$-th majorant contributes a factor at most $1/(pj+1)$.
These bounds allow arbitrary choices of the remaining coefficients
consistent with convexity.

The image lies in the disk of radius $a(1+0.00007)$, giving
$1/(1+0.00007)\le a\le1$ by area and the first coefficient.
Thus on $|\zeta|=\rho$ we have $|F(\zeta)-\zeta|\le0.00014$.
Use the nested convex images and supporting-normal limit in §4
of the gap estimate. With $\epsilon=0.00014$, the radial function
differs from one by at most $\epsilon$, and centering to kill its
first harmonic moves the origin by at most $1.3\epsilon$.
For almost every boundary point we can therefore choose $t$ such
that its centered position differs from $e^{it}$ by at most
$2.3\epsilon$, and the normal angle from $t$ by at most
$u+\alpha\pi/2$. The direction of the centered position differs
from $t$ by at most $\arcsin(2.3\epsilon)$. Consequently
$$
 \|f\|_\infty\le2.3\epsilon,\qquad
 \|f'\|_\infty\le (1+2.3\epsilon)
            \tan(u+0.0041\pi/2+\arcsin(2.3\epsilon))<0.0072 .
$$
This proves (R2) with $\tau=1$ and the second claim of (H1).

## 3. The low coefficients of the rotation speed

The identities
$$
 \zeta\frac{d}{d\zeta}\log\frac{F(\zeta)-F(0)}{a\zeta}
       =1/R-1,\qquad
 \log(F'/a)=\log\frac{F(\zeta)-F(0)}{a\zeta}-\log R
$$
hold near zero, with logarithms vanishing there. Put
$B_*=\sum_{j=2}^{499}|R_j|$. When $B_*<1$, expand both the reciprocal
and logarithm in $R-1$ through degree 499. The sum of the absolute
coefficients through that degree is submultiplicative under truncated
multiplication. Integration divides nonzero terms by at least two.
Hence
$$
 \sum_{j=2}^{499}|L_j|
   \le\frac{B_*}{2(1-B_*)}-\log(1-B_*)
   \le\frac{3B_*}{2(1-B_*)} .
$$
For $B_*\le3.3\cdot10^{-5}$ this is below $5\cdot10^{-5}$.
This proves the last claim of (H1). At a hypothetical nondisk
maximizer the modulus is at least the disk value, so all three
inequalities in (H1) must fail. The positive Fourier coefficients
of $V_{\rm rot}=\operatorname{Re}(iR)$ are $iR_j/2$ by continuity
of the quotient up to the boundary, proving (H2). The test leaves
open the case of a rotation null direction with sufficiently large
low coefficients.
