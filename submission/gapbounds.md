# Unrestricted resonances after missing low coefficients

Zongzheng Zhang, Tsinghua University  
Further comparison for [PC-90962](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605)

Let $\Omega$ be a bounded open convex planar section of area $\pi$,
$B$ the unit disk and $Q_\Omega$ the integral of the zero-trace
solution of $(-\Delta+i\omega)u=1$. Say a section satisfies the
condition at degree $p$ if there exists a Riemann map with
$$
             F'(\zeta)=a\left(1+\sum_{j\ge p} b_j\zeta^j\right),
                  \qquad a>0 .                                    \tag{G3}
$$
We impose no further support, amplitude or phase restrictions.
In particular $p$-fold rotational symmetry suffices by centering
at its fixed point. Condition (G3) also allows nonsymmetric maps.
All comparisons are strict for nondisks.

**Theorem.** The inequality $|Q_\Omega|<|Q_B|$ holds under (G3)
from zero through the following frequency limits.
$$
 \begin{array}{c|rrrrrrr}
 p&4&5&6&7&8&9&10\\ \hline
 \omega_{\max}&17&49&83&125&177&237&299\\[3pt]
 p&11&12&13&14&15&16&17\\ \hline
 \omega_{\max}&376&448&521&607&673&745&784
 \end{array}                                                      \tag{G4}
$$
For $p\ge56$ the result extends through $\omega=p^2/4$.
For $p\ge450$ it holds **at every frequency**.
Without missing coefficients beyond $p=2$ we also strengthen (U1)
of [the resonance estimate](uniform.md) to
$$
       \omega\le784,\qquad \omega\mu\le0.21,\qquad \mu=1-a^2 .     \tag{G5}
$$
With the maximum conformal radius normalization of that proof,
$\omega d\le0.05$, $d=P(\Omega)/(2\pi)-1$, suffices in (G5)
in place of the mass condition. Indeed for $\omega>17$ we have
$d<0.0032$ and $4.08\cdot0.05<0.21$ as in (U7). At lower frequencies
use [the comparison through 17](mixedband.md).

## 1. Initial coefficient estimates

Use the notation of the resonance estimate, with $g=F'/a-1$,
$S=1-a/F'$. Thus $p_n=n|a_n|^2$ are the masses of the coefficients
of $F$ for $n\ge p+1$. By §7 of [the earlier gap estimate](gaps.md)
we have
$$
        1+g=(1-\chi)^{-2/p},\qquad |\chi(\zeta)|\le|\zeta|^p .
$$
For $p>2$ this gives
$$
 \frac{\mu}{1-\mu}\le\sum_{j\ge1}\frac{c_j^2}{pj+1},\quad
 c_0=1,\quad c_j=c_{j-1}(1-(1-2/p)/j).
$$
We use the bound $c_{300}^2(301/300)^2/(2(p-2))$ on the tail
after index 300 from that proof and round $\mu$ upwards in units
of $10^{-7}$.

Replace the first index of the coefficient projection in (U2)
by $p$. The reciprocal multiplier now has norm at most $2^{2/p}$
since $|1-\chi|\le2$. The Hilbert–Schmidt norm squared of the
compressed strictly triangular multiplication by $g$ is
$$
 \sum_{j=p}^{n-1-p}(n-p-j)|b_j|^2\le
           \frac{(n+1-p)^2}{4}\frac{\mu}{1-\mu},
$$
by maximizing $(n-p-j)(j+1)$. For $\mu\le u$ the resulting prefix
factor is 1 through $n=2p$, since $gS$ starts in degree $2p$.
Thereafter use the smaller of an upper rounding of $2^{4/p}$
and $(1-e)^{-2}$ where $e=(n+1-p)\sqrt{u/(8(1-u))}$.
For $e\ge1/2$ use just the rounded cap. In (U3) all coefficients
above $N=128$ are assigned that cap.

## 2. Continuous frequency check

In (U5) the first quartic bound becomes
$K^2(mn-p(p+1))/(8mn)$ since the two omitted ends contribute
$p(p+1)$ in the constant-weight sum by §8 of the earlier gap
estimate. The second bound remains valid because adding nonnegative
terms for the missing indices increases it. Keep the cubic bounds
unchanged. Use only indices $m,n\ge p+1$ in (U6), starting
the output recursion at $2p+1$. The original infinite tail
estimate still dominates the restricted sum. In the last loss
in §4 of the resonance estimate one may replace the factor 16
by four times the rounded cap since the prefix factor in the
tail is that cap.

Run the verifier [verify_gapbounds.py](verify_gapbounds.py) with its local dependency
verify_uniform.py [verify_uniform.py](verify_uniform.py) and python-flint 0.9.0.
See the recorded output [verify_gapbounds-output.txt](verify_gapbounds-output.txt).

    python -I -B verify_gapbounds.py

For each of the 71 frequency blocks of the resonance estimate with
left endpoint $\alpha$, the program uses the first $p$ in (G4)
whose upper limit strictly exceeds $\alpha$. This covers every
claimed range since (G3) for higher $p$ implies it for lower $p$,
and the blocks are closed. It also tests $p=2$ and $u$ rounded up
from $0.21/\alpha$ in each block. The cap is rounded up in steps of
$0.01$ by raising to the power $p$ using integers. All remaining
bounds are as in the resonance estimate, using the actual preceding
prefix factor at each step of the descending summation. The same
angle argument and continuity prove (G4) and (G5). In particular
the normalization at a maximum conformal radius is needed only to
translate the mass condition to a perimeter condition.

## 3. A direct comparison through $k=p/2$

Let $p\ge56$, $k=\sqrt{\omega}$. From the product formula
$c_j=(2/(pj))\prod_{l=1}^{j-1}(1+2/(pl))$ and the harmonic sum bound,
$$
 c_j\le\frac{2 e^{2/p}}{p} j^{-1+2/p},\qquad
 \mu\le\frac{4e^{4/p}}{p^3}\left(1+\frac1{2-4/p}\right)
        <\frac{7}{p^3}.
$$
By (G4) it remains to consider $28\le k\le p/2$.
At equality of moduli let $\theta$ be the mean of the angles
$-\arg Q_B,-\arg Q_\Omega$. The spectral representation and
Cauchy–Schwarz give $\sin\theta\ge k^2|Q_B|/\pi\ge1-2/k$,
where the last step uses (IB2) of [the perimeter estimate](innerband.md).
Indeed $-\operatorname{Im}(Q_U/\pi)\ge k^2|Q_U/\pi|^2$ on either section.

In the notation of (U4) use zero trial and $K=1$. With $v$ the
homogeneous disk solution as a function of $t=\rho^2$, the bounds
in §1 of [the improved graph estimate](sharper.md) give
$\int_0^1|v|^2dt\le2/k$ and $|1-v^2|\le2.02k(1-\rho)$.
Thus for $n\ge p+1$,
$$
 k^2 L_n\ge1-4/k-2.02 k/(2n+1)>0.34.
$$
Here $nt^{n-1}dt$ has mean $1/(2n+1)$ for the variable $1-\rho$.
On the other hand the total subtracted energy in (C2) of
[the conformal estimate](conformal.md) divided by $\mu$ is at most
$$
 \frac1{2p^2}+\frac{\mu}{2}+\frac{\sqrt\mu}{2p}.
$$
Indeed (G1) of the earlier gap estimate with no congruence
restriction gives quartic cost at most $\mu^2/8$ and cubic cost
at most $\mu^{3/2}/(2p)$. In (C3) use
$A_n\le1/(2n(n+1))$, $|C_n|\le1/(4(n+1))$ and $B_0\le1/8$
by absolute values. Multiplied by $k^2$, the last displayed bound
is at most $(1+\sqrt{7/p}+7/p)/8<0.20$.
This forces a strictly positive projection at the midpoint,
contradicting equality. Continuity proves the comparison on
this whole interval.

## 4. A class with all frequencies and no symmetry requirement

Let $p\ge450$ and set $F(0)=0$ by translation. For $|\zeta|<1$,
$$
 |\arg F'(\zeta)|\le\pi/p,\qquad
 \left|\frac{F(\zeta)}{a\zeta}-1\right|
 \le\sum_{j\ge1}\frac{c_j}{pj+1}
 \le\frac{2 e^{2/p}}{p^2}\left(1+\frac1{1-2/p}\right)
 <5/p^2 .
$$
These follow from the positive-coefficient binomial expansion in
$\chi$, radial integration and the estimate in §3. Also $1-a\le7/p^3$.
The curves $F(\rho e^{it})$ enclose convex domains increasing to
$\Omega$, by positivity of $\operatorname{Re}(1+\zeta F''/F')$.
On them the position differs from $\rho e^{it}$ by at most $6/p^2$
and the exterior normal angle differs from $t$ by at most $\pi/p$.
It follows that the radial function about zero differs from one by
at most $\epsilon=6/p^2$. Center by §3 of the improved graph estimate
at distance at most $1.30\epsilon$ from zero, so the first harmonic
vanishes. At each differentiability point on the limiting boundary
the same normal estimate holds for some $t$ with centered position
within $13.8/p^2$ of $e^{it}$. Indeed approach the point on the
nested curves, extract converging parameters and normals, and use
uniqueness of the limiting supporting normal. Therefore
$$
 \|f\|_\infty\le13.8/p^2,\qquad
 \|f'\|_\infty\le(1+13.8/p^2)\tan(\pi/p+28/p^2)<0.0072 .
$$
This proves (R2) at $k\ge128$. The interval already covered in §3
and (G4) goes through $k=p/2\ge225$, proving the all-frequency
claim. For a concrete family beyond rotational symmetry take
$F'/a=1+\epsilon_1(\zeta^p+e^{i\pi/4}\zeta^{p+1}+\zeta^{2p})$
for sufficiently small $\epsilon_1>0$. The derivative has positive
real part and $1+\zeta F''/F'$ has positive real part, giving
univalence and convexity as above. The first two nonconstant
degrees are coprime, and the last is a resonant sum. The maximum
conformal radius is uniquely at zero because the nonconstant part
is bounded by $3\epsilon_1|\zeta|^2$. A rotational symmetry would
therefore lift to a disk rotation preserving both degrees, which
must be the identity.
