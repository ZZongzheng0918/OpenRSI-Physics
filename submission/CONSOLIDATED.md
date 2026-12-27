# The disk uniquely maximizes oscillatory flow among convex sections

**Physics Commons PC-90962 · Full solution for review**  
Zongzheng Zhang, Tsinghua University · 27 December 2026

## Theorem and proof in dependency order

Let $\Omega\subset\mathbb R^2$ be bounded, open and convex with area $\pi$, and let $B$ be the unit disk. For each finite real $\omega\ge0$ let $u$ solve $(-\Delta+i\omega)u=1$ in $H^1_0(\Omega;\mathbb C)$ and write $Q_\Omega=\int_\Omega u$. Then
$$
|Q_\Omega|\le |Q_B|,\qquad
|Q_\Omega|=|Q_B|\quad\Longleftrightarrow\quad\Omega=B+x,\quad x\in\mathbb R^2.
$$

**Reading convention.** This is one computer-assisted proof. The numbered steps below state exactly which conclusions are needed. The main comparison, the arithmetic audit and the supporting proofs follow in this file. The linked short manuscripts permit separate reading. Section numbers and equation labels in each appendix are local to that appendix. Historical comments about a range still open refer only to the individual lemma in question. Only the implications identified below are claimed here. Earlier symmetry tests, local shape-variation arguments and classification of junctions are unnecessary.

**1. Reduce to a single contact.** Fix a nondisk, write $q=Q/\pi$, $k=\sqrt\omega$, $r=P/(2\pi)=1+d$. The spectral probability measure places mass $|\int_\Omega\varphi|^2/\pi$ on each real normalized Dirichlet eigenmode of eigenvalue $\lambda$. Thus $q=\mathbb E(\lambda+i\omega)^{-1}$ is continuous, with positive real part. Strict comparison at zero follows from (C6) of [conformal](conformal.md). Any failure at a positive finite frequency would give a first equality. Write $\theta_U=-\arg q_U$. At equality the projection of $q_B-q_\Omega$ in direction $(\theta_B+\theta_\Omega)/2$ vanishes. Positive projections in two directions less than $\pi$ apart enclosing that direction are incompatible with equality. This uses the modulus after integration and imposes no phase condition.

**2. Obtain a starting interval and an initial perimeter bound independently.** Normalize the Riemann map at a maximum of the conformal radius. Then $F'(0)=a>0$, $F''(0)=0$ and $\mu=1-a^2=\sum_{n\ge3}n|a_n|^2>0$. On $[0,29/4]$ the two shifted-energy tests and (C7) imply $\mu<0.267$ at a first contact. The two directions (C8) and the interval and tail estimates (C9)–(C10) exclude it. This step uses no perimeter threshold.

The inequalities (18)–(21) of [global](global.md) rule out $r\ge1.17$ or $kd\ge2.45$. Write $x=k/r$. The [curvature estimate](curvature.md) covers $1.12\le r\le1.17$ on $2.25\le x\le17$. Below that use $(2.25\cdot1.17)^2<29/4$. Above it, $k\ge x+2$ suffices through $x=36$ by (21), followed by the large-$x$ comparison of §11. The [translated hull](heat_extra.md) covers $1.06\le r\le1.12$ on $2.4\le x\le40$. Use $(2.4\cdot1.12)^2<29/4$ below and $40\cdot1.06\cdot0.06>2.45$ above. Consequently it suffices to consider $r<1.06$.

**3. Extend the low-frequency comparison to 26.** The [coupling estimate](coupling.md) through 10 splits at $q_\Omega(0)=0.1064$. Below or at that cutoff, (D1)–(D3) compare the squared spectral averages via their monotonicities and a projection at 10. Above it, (C7) gives $\mu<0.267$ and the triangular estimates (D4)–(D9) apply in both directions. On $[10,14]$ use [inverse](inverse.md). For $r\ge1.038$, its five projections and the interpolation in $\omega^2$ exclude any competitor. Otherwise (I4) gives $\mu<0.154$. The trial (I5) with $S=1-a/F'$ and its two directions exclude equality. The variational step is proved in [phase](phase.md).

Now use [tail](tail.md), [angles](angles.md) and [contact](contact.md) to rule out $r\ge1.04$, and $kd\ge0.182$ when $k\le7.5$. These comparisons already have all inputs required, including the comparison through 14. For $r<1.04$ we have $a>0.91543$, $\mu<0.162$. Apply [mixedband](mixedband.md) on $[14,17]$ and [mixed2](mixed2.md) on $[17,22]$. The shifted first direction restricts $\theta_\Omega$ so the last two directions enclose the midpoint. In [mixed3](mixed3.md) on $[22,26]$ two shifted tests successively give $\theta_\Omega>\theta_B-0.14$ and $\theta_\Omega>\theta_B-0.045$, and two unshifted tests give the contradiction. All endpoints are included.

**4. A bound at the far end before invoking the cubic proof.** The [inner parallel estimate](innerband.md) gives (IB1). The $K=64$ column of [outer2](outer2.md) then excludes $k^2d\ge2$ for $k\ge64$. For $d\le1/4000$ and $k\ge64$ use the second graph estimate of [bands](bands.md). Its inputs are the disk recurrence and analytic bounds of [proof](proof.md), [explicitwindow](explicitwindow.md), the interval numerator estimate in [bridge](bridge.md) §1 and the [cylinder argument](shear-source.md). In particular the actual numerical test of (Cyl3) uses its own lower bound $0.273/1.048>0.26$. The more general symmetry and small-frequency parts of the band theorem are unnecessary. For $\omega\ge8000$ the alternative $d>1/4000$ implies $k^2d>2$, proving strict comparison there.

Apply the three lists in [outer3](outer3.md). For $k\ge90$ the preceding bound suffices. For $\sqrt{4500}\le k\le90$ either $d\le1/4000$ or §5 of that appendix excludes the competitor using the last two lists. This proves the $\omega\ge4500$ assertion. The two-time bounds (OT2) on $[7.5,67.5]$ and the $kd$ bound in step 3 at $k\le7.5$ give the other assertion of (OT1), since $1.365/7.5=0.182$.

**5. Near the disk at high frequency.** In [triples](triples.md) we need (T6) and the resulting implication $k\ge22,\ d\le0.001$. The comparison at $k\ge67.5$ is already available from step 4. For the intervening frequencies use the second row of (T6), the perimeter conversion in §6, the cubic and residual estimates (T7)–(T13), and the joint bounds. Thus when $\omega\ge1100$ and $k\le67.5$, the only possibility is $d>0.001$. Then $\omega d>1.1$ for $k\le40$ and $\omega d>1.6$ above 40. Both contradict (OT2). This proves strict comparison for $\omega\ge1100$.

**6. Narrow the remaining interval.** With steps 1–5 available, [outer4](outer4.md) applies. Its six lists first reduce the perimeter threshold to 1.02 on $[5.09,25.5]$, independently handle $[25.5,33.5]$, remove the two outer ranges of $v$, and then bound the central range. This gives the table and the 0.034 phase bound. On $[22,25.5]$ and $[25.5,33.5]$ respectively we get $d<0.465/22^2$ and $d<0.575/25.5^2$, both below 0.001. Step 5 excludes both. On $[16,22]$ we get $d<0.51/16^2<0.00210$ and use only row four of [inner4](inner4.md). Its finite-rank criterion (R4) is checked on 39 cells here, with maximum upper bound 0.94769. Its other rows and the special-case columns of (T5) are unnecessary.

**7. Exclude the last contact.** Necessarily $26<\omega<256$. The main comparison below uses the perimeter and phase bounds just proved. Equations (2) and (3) make no restrictions on the support or phases of the Taylor coefficients. The two projections are at least $0.001\mu/A^{3/2}>0$ by (4) and (5), where $A$ is the left endpoint in $\omega$. Because $5.099^2<26$ and the last cell reaches $k=16$, the computation covers the entire interval. Step 1 gives a contradiction. Translations preserve the equation and the integral. This proves the asserted equality classification. The conformal exhaustion and the Lipschitz graph estimates apply to convex sections with corners and straight sides without any regularity of a hypothetical optimizer.

**Attribution and verification.** The [question](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605) is due to Xinglang Zhang and Zhiqing Cui. Their [#9437](https://github.com/OpenRSI-Foundation/physics-commons/issues/9437) gives qualitative near-disk and high-frequency results. Their unknown thresholds are not inputs here. Our earlier [#9471](https://github.com/OpenRSI-Foundation/physics-commons/issues/9471) includes the comparison through 14. We supply the arguments here, including the earlier steps, for review independent of either previous assessment. See the [certificate map](CERTIFICATES.md) for the numerical interfaces and [sources and commands](../README.md). This is a computer-assisted proof for expert review.

## Contents

* [§1 · A contact argument for the oscillatory pipe inequality](#part-1) · [contact4.md](contact4.md)
* [§2 · Certificate map and arithmetic audit](#part-2) · [CERTIFICATES.md](CERTIFICATES.md)
* [§3 · A comparison through frequency 29/4 by conformal transplantation](#part-3) · [conformal.md](conformal.md)
* [§4 · Explicit global comparison](#part-4) · [global.md](global.md)
* [§5 · A sharper perimeter threshold from the heat curvature](#part-5) · [curvature.md](curvature.md)
* [§6 · Heat inequalities from a translated Brownian hull](#part-6) · [heat_extra.md](heat_extra.md)
* [§7 · A comparison for every convex section through frequency 10](#part-7) · [coupling.md](coupling.md)
* [§8 · Restoring phase information in the conformal estimate](#part-8) · [phase.md](phase.md)
* [§9 · A reciprocal-derivative test and a comparison through frequency 14](#part-9) · [inverse.md](inverse.md)
* [§10 · A frequency-perimeter bound by projection at exit](#part-10) · [tail.md](tail.md)
* [§11 · A common angular cover for all the heat projections](#part-11) · [angles.md](angles.md)
* [§12 · Real shifts and the perimeter at a possible contact](#part-12) · [contact.md](contact.md)
* [§13 · A comparison through frequency 17 for arbitrary convex sections](#part-13) · [mixedband.md](mixedband.md)
* [§14 · A radial correction and the comparison through frequency 22](#part-14) · [mixed2.md](mixed2.md)
* [§15 · A frequency-dependent perimeter constraint and a four-direction estimate](#part-15) · [mixed3.md](mixed3.md)
* [§16 · A perimeter comparison at inverse frequency scale](#part-16) · [innerband.md](innerband.md)
* [§17 · A two-point estimate for the distance measure](#part-17) · [outer2.md](outer2.md)
* [§18 · Uniform stability of the circular pipe and a high-frequency inequality](#part-18) · [proof.md](proof.md)
* [§19 · Explicit bounds for the remaining frequency window](#part-19) · [explicitwindow.md](explicitwindow.md)
* [§20 · A finite condition on the lowest modes of a possible maximizer](#part-20) · [bridge.md](bridge.md)
* [§21 · A shear estimate on the logarithmic cylinder](#part-21) · [shear-source.md](shear-source.md)
* [§22 · Splitting the slope products by angular frequency](#part-22) · [bands.md](bands.md)
* [§23 · Two-time heat inequalities and a smaller frequency window](#part-23) · [outer3.md](outer3.md)
* [§24 · A cubic identity for resonant log-radius perturbations](#part-24) · [triples.md](triples.md)
* [§25 · A curvature measure and a weighted spectral test on log-radius graphs](#part-25) · [inner4.md](inner4.md)
* [§26 · Real shifts, heat projections and phase control at a possible contact](#part-26) · [outer4.md](outer4.md)

---

<a id="part-1"></a>

## 1. A contact argument for the oscillatory pipe inequality

Zongzheng Zhang, Tsinghua University · Computer-assisted proof for review, 27 December 2026

This is a computer-assisted proof for the convex class in [PC-90962](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605). The domain is an arbitrary bounded open convex subset of the plane of area $\pi$. For $\omega\ge0$ let $u$ be the weak Dirichlet solution of
$$
 (-\Delta+i\omega)u=1,\qquad q_\Omega=\pi^{-1}\int_\Omega u.
$$
Use $B$ for the unit disk. Boundary regularity beyond convexity is never assumed. The proofs referenced below are part of the argument. The computational certificates check explicit inequalities in those proofs.

**Claim.** For a nondisk and every finite $\omega\ge0$,
$$
                       |q_\Omega|<|q_B|.
$$
Translations of the disk give all equality cases. Conjugation supplies negative real frequencies if desired.

### 1. What remains after the outer and inner comparisons

Put $k=\sqrt\omega$, $r=P(\Omega)/(2\pi)=1+d$. We use the following results for general convex sections.

1. The [four-direction comparison](mixed3.md) proves strict comparison for $\omega\le26$. Its inputs are the successive comparisons through $29/4$, 10, 14, 17 and 22 in [conformal](conformal.md), [coupling](coupling.md), [inverse](inverse.md), [mixedband](mixedband.md) and [mixed2](mixed2.md).
2. The [real-shift and heat comparison](outer4.md) proves strict comparison for $k\ge22$. This uses the earlier [cubic proof](triples.md), its [cylinder coordinates](shear-source.md), and the [two-time bounds](outer3.md). In particular a competitor with $22\le k\le25.5$ would have $d<0.465/22^2<0.001$, and one with $25.5\le k\le33.5$ would have $d<0.575/25.5^2<0.001$. Both are excluded by the cubic proof, which also treats $\omega\ge1100$.
3. If $16\le k\le21$, a competitor must have $d<0.51/16^2<0.00210$. For $21\le k\le22$ it must have $d<0.465/21^2<0.00210$. The [curvature measure estimate](inner4.md) excludes both. Only its row $[16,22]$ is needed here.
4. At a contact $|q_\Omega|=|q_B|$, [outer4](outer4.md) gives
$$
 |\theta_B-\theta_\Omega|<0.034,\qquad k^2d<D,\qquad
 \theta_U=-\arg q_U .
$$
We use the following original bounds from that note, regardless of further improvements.

| $k$ | $D$ | $k$ | $D$ |
|---|---:|---|---:|
| $[5.09,5.14]$ | .90 | $[5.14,5.30]$ | .87 |
| $[5.30,5.40]$ | .84 | $[5.40,5.50]$ | .81 |
| $[5.50,5.65]$ | .78 | $[5.65,5.85]$ | .75 |
| $[5.85,5.925]$ | .72 | $[5.925,6.05]$ | .69 |
| $[6.05,6.60]$ | .66 | $[6.60,9.40]$ | .68 |
| $[9.40,10]$ | .71 | $[10,12]$ | .68 |
| $[12,16]$ | .57 | | |

All of these inputs precede the argument below. In particular they use no comparison established by this note.

For a fixed nondisk, if strict comparison fails, continuity from zero gives a contact with $5.099<\sqrt{26}<k<16$. Fix the closed frequency cell $[A,B_1]$ in $\omega$ containing it, as specified in §6. Take the two fixed angles
$$
 \theta_\pm=\theta_B((A+B_1)/2)\ \pm
                     \left(0.018+\frac{B_1-A}{2A}\right).
$$
The spectral expansion gives $|q'_B|\le-\operatorname{Im}q_B/\omega$, hence $|\theta'_B|\le1/\omega$. Thus the two angles strictly bracket $(\theta_B+\theta_\Omega)/2$. Their separation is less than $\pi$. The proof below gives
$$
 D_\theta=\operatorname{Re}\{e^{i\theta}(q_B-q_\Omega)\}>0
                         \quad(\theta=\theta_-,\theta_+).
 \tag{1}
$$
A positive linear combination of the two unit vectors gives the intermediate direction. Its projection must vanish at equal moduli. This contradiction proves the claim and covers any possible maximizer with straight sides, without moving a junction.

### 2. A family of constraints on the conformal mass

As in [the conformal proof](conformal.md), center the Riemann map at a point of maximum conformal radius and fix its phase. In disk coordinates write
$$
 F(z)=a_0+az+\sum_{n\ge3}a_nz^n,\quad
 a>0,\quad p_n=n|a_n|^2,\quad\mu=1-a^2=\sum_{n\ge3}p_n>0.
$$
The quadratic coefficient vanishes by stationarity. If $\mu=0$ the map is affine and the section a disk. With $f=\sqrt{F'}$ one has $f_0=\sqrt a$, $f_1=0$, $\sum_{j\ge2}|f_j|^2=r-a$ by convex exhaustion. The coefficient variance identity of [inverse, §2](inverse.md) with $X=|f_2|^2$ gives
$$
 r^2-1\ge a(r-a)-aX/3,\qquad r^2-1\ge2a(r-a)/3+X^2/2 .
$$
In the cell put $d_0=D/A$, $r_0=1+d_0$, $u_0=4.08d_0$. We have $r<r_0<1.04$ and $a>0.91543$ by [mixedband, §1](mixedband.md). In fact $\mu<u_0<0.15$. Otherwise $0.91543\le a\le\sqrt{1-u_0}$. Use the first inequality for $X\le2.69d_0$ and the second for $X\ge2.69d_0$. After replacing $X$ by this cutoff the differences of the right sides from $r^2-1$ decrease in $r$ and are concave in $a$. The verifier checks strict positivity at $r=r_0$ and both ends in $a$.

Here is an additional constraint, useful precisely when the second harmonic has to carry much of the mass. For any $z_*>0$,
$$
 \sum_{n\ge3}\frac{n p_n}{4a+(n-4)_+ z_*}
                  \le (r-a)+(r-a)^2/z_* .                         \tag{2}
$$
Indeed $na_n=2\sqrt a\, f_{n-1}+\sum_{j=2}^{n-3} f_j f_{n-1-j}$. Weighted Cauchy–Schwarz with squared weights $4a,z_*,\ldots,z_*$ gives the summand bound $|f_{n-1}|^2+\sum_{j=2}^{n-3}|f_j f_{n-1-j}|^2/z_*$. Sum and use Parseval. In a mass cell $0<u\le\mu\le v$ set
$$
 f_n^*=\frac{n}{4\sqrt{1-u}+(n-4)_+ z_*}
  -\left(\frac1{1+\sqrt{1-v}}+\frac{d_0}{u}\right)
     \left(1+\frac{r_0-\sqrt{1-v}}{z_*}\right).
$$
Then $\sum f_n^*p_n\le0$ by (2) and $(1-a)/\mu=1/(1+a)$. For $z_*\le0.9$ the sequence is nondecreasing. Therefore the value at $N+1$ suffices for all higher degrees. We shall use (2) twice, to shift the diagonal and to redistribute the costs of products. On a cell containing zero both changes are omitted.


### 3. The projected resolvent inequality and a short recursion

Use $t=|z|^2$, angular mean $\langle\cdot\rangle$, disk average $[\cdot]$ and the notation
$$
 \begin{gathered}
 g=F'/a-1=\sum_{n\ge3}x_n z^{n-1},\quad x_n=na_n/a,\quad
 S=g/(1+g),\quad T=gS=\sum_{j\ge5} y_j z^{j-1},\\
 V_0(t)=I_0(\sqrt{i\omega t})/I_0(\sqrt{i\omega}),\qquad
 W+iV=e^{i\theta/2}V_0(t).
 \end{gathered}
$$
The convex mapping criterion gives $|S(z)|\le |z|^2$ by [inverse, §3](inverse.md). For the rest of the proof the letter $d$ in a radial function denotes a real polynomial, distinct from the perimeter excess. Take real $d(t),c(t)$ vanishing at one and let $\psi=d(t)\operatorname{Re} S+\mu c(t)$. The projected resolvent inequality (I5) uses a real trial for the imaginary part. With $\rho=|F'|^2$, $H=\rho-1$, the cost of the second resolvent term is bounded by
$$
 [ (WH+\omega\rho\psi)(-\Delta_B)^{-1}(WH+\omega\rho\psi)]
                -2[VH\psi]+[|\nabla\psi|^2].
$$
This follows by completing squares in the real and imaginary parts in the Dirichlet norm. The equality $\rho\operatorname{Re} S=\rho-a\operatorname{Re}F'$ makes the source quadratic in the unbounded function $g$.

We give all the scalar quantities needed to implement the test. Let
$$
 \begin{gathered}
 X=W+\omega(d/2+\mu c),\qquad Y=W+\omega(d+\mu c),\qquad Z=W-\omega(1-\mu)c,\\
 {\cal K}_{ijL}(f,h)
 =\tfrac14\int_0^1 t^{L-1}
    \left(\int_0^1 u^{i-1}f(tu)du\right)
    \left(\int_0^1 v^{j-1}h(tv)dv\right)dt .
 \end{gathered}
$$
Here $X,Y,Z$ are the weights $W_1,W_2,W_0$ of [mixed2, §2](mixed2.md). Unless specified otherwise all radial integrals use $dt$ over $[0,1]$. Set
$$
 \begin{aligned}
 L_n&=\int (nt^{n-1}-1)2WV/\omega,\\
 A_n&=2n{\cal K}_{n,n,n+1}(X,X),\quad C_n=n{\cal K}_{1,n,n+1}(Z,Y),\\
 B_0&={\cal K}_{1,1,2}(Z,Z)+2\int cV+4\int t(c')^2,\\
 H_n&=L_n+2n\int t^{n-1}(d+\mu c)V-(1-\mu)A_n+\mu(2C_n-B_0).
 \end{aligned}
$$
For $m,n\ge3$, put $L=m+n$, $l=L-1$, $\tau_3=13/10$ and $\tau_j=1$ for $j\ge4$. Use
$$
 G_{mn}=2mnl\big({\cal K}_{m,l,L}(X,Y)+{\cal K}_{n,l,L}(X,Y)\big),
$$
$$
 Q_{mn}=\sum_{\substack{p+q=L\\p,q\ge3}}
 \frac{pq\tau_p\tau_q}{2\tau_m\tau_n}
 \left(\frac ij{\cal K}_{i,i,L}(Y,Y)+\frac ji{\cal K}_{j,j,L}(Y,Y)\right),
 \quad i=\max(m,p),\ j=\max(n,q).
$$
These are (B11), (B12) before the gradient of $d\operatorname{Re} S$, and (B5). For example $WH+\omega\rho\psi=aX(2\operatorname{Re}(F'-a))+Y|F'-a|^2-\mu Z$. The monomial Poisson pairing is (D5) of [coupling](coupling.md). Cauchy–Schwarz in the outer integral and weighted AM–GM on pairs of coefficients give $Q_{mn}$ as in [mixedband, §3](mixedband.md). This is an upper bound, including repeated indices.

The outstanding gradient cost is $2\sum_{n\ge3}I_n|x_n-y_n|^2$ with $I_n=\int t^n(d')^2>0$ by (I7). Absent coefficients are zero. To retain signs choose $7\le L_0\le J\le44$ and $e>0$. For $l\le J$ use
$$
 y_l=(g^2)_l-\sum_{j=5}^{l-2}x_{l+1-j}y_j,\qquad
 (g^2)_l=\sum_{m+n=l+1}x_m x_n ,
$$
where coefficient labels refer to power $l-1$. The term from $(g^2)_l$ is kept with its sign. As in (B10), summing the remaining cross terms first in $j$ and using Young's inequality costs
$$
 e\sum_{j=5}^{J-2} I_j|y_j|^2+
 \frac1e\sum_{j=5}^{J-2}\frac{1}{I_j}
 \left|\sum_{l=j+2}^{J} I_l\bar x_l x_{l+1-j}\right|^2
$$
before multiplying by two. Bound the square by $\mu/(1-\mu)$ times $\sum_{l=j+2}^J (l+1-j)I_l^2|x_l|^2$ using $\sum |x_i|^2/i=\mu/(1-\mu)$. For $l>J$ apply $2|x_l y_l|\le |x_l|^2/e+e|y_l|^2$. Thus the total remaining $|y_l|^2$ price is at most $(1+e)I_l$.

**A recursive improvement.** Decompose $I_l=I_{\max(l,L_0)}+(I_l-I_{L_0})_+$. Since $S/z^2$ is an analytic contraction, multiplying a Taylor truncation of $g$ by this function and projecting gives
$\sum_{l=5}^j|y_l|^2\le\sum_{n=3}^{j-2}|x_n|^2$. Summation by parts bounds the first part of $\sum I_l|y_l|^2$ by
$\sum_n I_{\max(n+2,L_0)} |x_n|^2$.
For the second part initialize $b_l=I_l-I_{L_0}$ for $5\le l<L_0$. In descending order $l=L_0-1,\ldots,7$ add
$$
 \frac{2u_0}{1-u_0}(l+1-j)b_l\quad\text{to }b_j\quad(5\le j\le l-2),
$$
then replace $b_l$ by $2b_l$. The result bounds the second part by $\sum_{5\le l<L_0}b_l|(g^2)_l|^2$. In fact
$$
 |y_l|^2\le 2|(g^2)_l|^2+
 \frac{2\mu}{1-\mu}\sum_{j=5}^{l-2}(l+1-j)|y_j|^2.
$$
This is the same weighted Cauchy–Schwarz inequality. At $5,6$ the coefficients of $T$ and $g^2$ agree exactly. Finally there are $l-4$ ordered pairs in $(g^2)_l$. Bound the squared sum by $l-4$ times the sum of squares. This short recursion avoids charging the lowest orders for an arbitrary product of unit Hardy norm.

Consequently put $b_l=0$ for $l\ge L_0$ and define
$$
 \begin{aligned}
 \Gamma_n&=2n\{(1+{\bf1}_{n>J}/e) I_n+(1+e)I_{\max(n+2,L_0)}\},\\
 E_n&={\bf1}_{n\le J}\frac{2n I_n^2}{e}\sum_{j=5}^{n-2}\frac{n+1-j}{I_j},\\
 h_n&=H_n-\Gamma_n/(1-\mu)-\mu E_n/(1-\mu)^2,\\
 q_{mn}&=Q_{mn}+2(1+e)b_l(l-4)mn/(1-\mu)^2,\\
 g_{mn}&=\left|G_{mn}-{\bf1}_{l\le J}\frac{4mnl I_l}{(1-\mu)^2}\right|.
 \end{aligned}
$$
In particular the sign of the cubic adjustment is fixed before taking the absolute value. In the notation here $g_{mn}$ does **not** include a square-root denominator. We obtain
$$
 D_\theta\ge \sum_n h_n p_n-\sum_{m,n}q_{mn}p_mp_n
       -\sqrt{1-\mu}\sum_{m,n}g_{mn}
             \sqrt{\frac{p_m p_n p_l}{mnl}}.                     \tag{3}
$$
The sums are over ordered pairs. The change from (B13) is a finite extra calculation with the same signed terms. All arguments apply to infinite series. The analytic derivative is in Bergman $L^2$, the real trial with zero trace follows by dilation in (I7), and the pairing and quartic estimates pass by strong convergence of the linear factors in $L^2$, convergence of the squares in $L^1$ and weak lower semicontinuity of the bounded Dirichlet dual norms as in (B4). The estimates below also bound the absolute cubic sum.


### 4. Paying for all resonances

On a positive mass cell choose $\lambda,\beta\ge0$, allowing zero. Define
$$
 \widehat h_j=h_j+\lambda f_j^*,\qquad w_j=1+\beta f_j^* .
$$
On the first cell use $\widehat h=h$, $w_j=1$. We may round both numbers down. The change in (3) can only decrease the right side, and $\sum w_jp_j\le\mu$ by (2). The verifier requires all $w_j>0$.

Write $\epsilon=0.001/A^{3/2}$. It suffices to exhibit nonnegative reserves $b'_j$ with $a_j^*=\widehat h_j-b'_j>0$ such that
$$
 \Delta_{mn}=\frac{a_m^*w_n+a_n^*w_m}{2}-\mu q_{mn}-\epsilon>0,\qquad
 b'_l\ge\frac{\mu(1-\mu)}4\sum_{m+n=l+1}
                         \frac{g_{mn}^2}{mnl\Delta_{mn}} .        \tag{4}
$$
Indeed Young's inequality charges $\Delta_{mn}p_mp_n/\mu$ and the corresponding summand of the reserve times $p_l$. After summing, the weighted diagonal costs at most $\sum a_j^*p_j$, leaving $\epsilon\mu$. Thus (1) is strict however small the positive mass.

The construction in `budget` starts with $b'_3=b'_4=0$ and uses (4) in ascending order for $5\le l\le N=140$. All inputs $m,n$ are at most $l-2$. Off-diagonal pairs are counted twice. On a mass cell $[u,v]$ use $v$ and $v(1-v)$ since $v<1/2$. All $q_{mn}$ have nonnegative upper bounds. For $l>N$ take the same reserve $b'=\lceil 10^{10}\cdot0.065/A\rceil/10^{10}$ at each index. The next section gives the requisite infinite bounds.

### 5. The infinite tail

Let $K$ bound $|X|,|Y|,|Z|$ pointwise for the whole cell and $0\le\mu\le u_0$. The finite tables include all $3\le m\le n\le M=44$. Otherwise $n>M$, so $L\ge M+4$ and no gradient correction to $q_{mn},g_{mn}$ occurs. As in (B6),
$$
 \begin{aligned}
 g_{mn}&\le K^2/2=:g_*,\\
 q_{3n}&\le K^2\left(1/(8\tau_3)+(1-1/\tau_3)/(2(M+4))\right)=:q_3^*,\\
 q_{mn}&\le K^2\left(1/8+(\tau_3-1)/(2(M+4))\right)=:q_4^*
                                      && (m\ge4).
 \end{aligned}
$$
In detail $4ijL|{\cal K}_{ijL}|\le K^2$. Before the $\tau$ weights, each quartic summand is at most $K^2pq/(4ijL)\le K^2/(4L)$. The sum of $pq/(ij)$ is $(mn-6)/(2mn)$ times $L$, by summing $p/m$ up to $p=m$ and $(L-p)/n$ thereafter. At most two terms have $p=3$ or $q=3$.

For $n>N$ use
$$
 H_\infty=\frac{\sin\theta}{\omega}-2\int WV/\omega-\mu B_0 .
$$
The first term is essential since $V_0(1)=1$. We have $|V_0|\le1$ and $|\partial_t V_0|\le0.6 k$. The first assertion follows from subharmonicity of $|V_0|^2$. For the second, the radial derivative in $t$ solves $t f''+2f'=(i\omega/4)f$, so its squared modulus is subharmonic on the four-dimensional ball in squared radial coordinates. The boundary magnitude is $|z I_1(z)/I_0(z)|/2$ with $z=k e^{i\pi/4}$. The barrier at the end of [outer4](outer4.md) bounds this by $(k+1/2+0.28/k)/2<0.6 k$.

If $D_d,D_c$ bound $|d'|,|c'|$ and $T_*$ bounds $n I_n$ for $n>N$, then
$$
 h_n\ge H_\infty-
 \frac{1.2/\sqrt A+2(D_d+u_0 D_c)+u_0 K^2}{N+2}
 -\frac{K^2}{2(N+1)(N+2)}-
 \frac{2(2+e+1/e)T_*}{1-u_0}.                                   \tag{5}
$$
This follows from $|1-V_0^2|\le1.2k(1-t)$, the endpoint conditions, $A_n\le K^2/(2n(n+1))$ and $2|C_n|\le K^2/(2(n+1))$. To bound $nI_n$, expand $(d')^2$ in the degree-100 Bernstein basis. Replace coefficient $j$ by the maximum of the absolute upper bounds from $j$ onward. The resulting polynomial $P$ is nonnegative, decreasing, and dominates $(d')^2$. Since $(n+1)t^n$ is the density of the maximum of $n+1$ independent uniform variables, $T_*=(N+1)\int t^N P(t)dt$ suffices. The code integrates the basis by the beta integral. The same majorant at zero supplies $D_d^2$, and the procedure also gives $D_c^2$.

For $l>N$ the larger input is at least $N/2+1$. The least diagonal after reserves and the least weight on this range, including (5) and the common reserve, are combined with the corresponding quantities for $m=3$ or $m\ge4$ to give a uniform lower bound $\Delta_*>0$. Finally
$$
 \sum_{m+n=l+1}\frac1{mnl}
   =\frac{2(H^{\rm harm}_{l-2}-3/2)}{l(l+1)}
   \le\frac{10}{(N+1)(N+2)} .
$$
Here $H^{\rm harm}_j$ is a harmonic number. The ratio decreases from $l=N+1$ by direct subtraction, and $\log N<5.5$. The verifier checks $5v(1-v)g_*^2\le2\Delta_*(N+1)(N+2)b'$. This proves (4) also for every unlisted output.


### 6. The finite certificate

Run `python -I -B verify_contact4.py` with python-flint 0.9.0 and NumPy, keeping assertions enabled. The [record](verify_contact4-output.txt) lists the two directions of each frequency cell, the input perimeter constant in thousandths and a lower bound on the smallest pair gap in units of $10^{-10}$. Only its sign matters.

**Partition and trial functions.** Starting at $k=5.099$, take steps in thousandths of $k$ of 10 below 5.5, 12 up to 6.05 and $\lfloor 1000k/125\rfloor$ thereafter, shortening the last step to each band endpoint in §1. Test both directions on each closed cell. Divide the mass interval into 56 equal parts up to 6.05 and 24 thereafter. The implementation uses the actual coefficients of the trial polynomials, enforces the two zero traces by construction and checks both suprema are below 0.09. They have degree at most 34.

The lower band starts from the polynomials in [mixed3](mixed3.md), scaled by 25 divided by the middle squared wavenumber. For the upper band use a polynomial approximation to the mode-two correction from the disk resolvent. With
$$
 H_j(s)=\sum_{n\ge0}(s/4)^n j!/(n!(n+j)!),\quad
 s=i(A+B_1)/2,\qquad \mathfrak q=H_1(s)/(2H_0(s)),
$$
the profile motivating the trial is
$$
 \tfrac13\operatorname{Im}
 \left[e^{i\theta/2}\mathfrak q
 \left(\frac{H_2(st)}{H_2(s)}-t\frac{H_1(st)}{H_1(s)}\right)\right].
$$
Use the factors and the blend specified by `default` and `build_trial`. Rounding candidate values to dyadic numbers selects particular real coefficients. The constant term is fixed afterwards. Integer choices of $L_0,J$ are checked. No optimality of these choices is required. The only other uses of floating point select trial parameters or format diagnostics.

**Frequency and mass enclosures.** The three weights are affine in mass. Their products are quadratic and $H_n$ is at most cubic. At each of six equally spaced nodes in $\omega$ (including the endpoints), use the four equally spaced mass nodes and the inverse Bernstein evaluation matrix of degree three. In frequency use the corresponding matrix of degree five. These commute. Take frequency extrema of the tensor coefficients separately for each mass coefficient, then subdivide in mass by nonnegative Bernstein weights. For a mass grid of $s_0$ parts the $j$-th row for subinterval $[i,i+1]$ in grid units consists of the coefficients of
$$
 s_0^{-3}(s_0-i+iX)^{3-j}(s_0-i-1+(i+1)X)^j .
$$
This encloses every point of each real cell. The nonpolynomial gradient charges use outward bounds at the two mass endpoints, including both extremes for the signed correction to $G_{mn}$.

To bound the interpolation error, on the complex disk of radius $\omega/2$ centered at any real $\omega$ in a cell, continue the two signs of the disk response separately. Take their half-sum and their difference divided by $2i$ after opposite constant phase rotations. On that disk each normalized homogeneous response is bounded by $1+k/\sqrt2<13$. Indeed let $R=(-\Delta_B\pm i\omega)^{-1}$. The spectral theorem gives $\|R\|_{2\to2}\le1/\omega$ and
$$
 \|R\|_{2\to\infty}^2\le2\|(-\Delta_B+\omega)^{-1}\|_{2\to\infty}^2
                 \le 1/(2\pi\omega).
$$
For the first inequality factor through the real resolvent and use $(x+\omega)^2\le2(x^2+\omega^2)$. For the second compare the squared kernel norm with $\int_0^\infty t e^{-\omega t}(4\pi t)^{-1}dt$ by Dirichlet heat kernel domination. Subtract the solutions with common boundary value one. The difference is the shifted resolvent applied to the real-frequency solution times the parameter increment up to a unit factor, and the Neumann series costs at most two. The unnormalized $L^2$ norm of that solution is at most $\sqrt\pi$. This proves both the bound and holomorphy.

Thus $|W|,|V|\le13$ and $|X|,|Y|,|Z|<53$ even at the endpoint masses, using $|\omega_{\mathbb C}|\le384$. The kernel estimate in §5 applies with 53 and to mixed endpoint products. The degree-two Bernstein product coefficients are the same-endpoint products and the average of crossed products. Multiplication by mass or one minus mass and elevation to degree three use convex combinations of such terms with the corresponding endpoint factors. The bound 3000 therefore covers every frequency-dependent quantity interpolated, also for each mass coefficient. In detail $|G_{mn}|\le53^2/2$, $|Q_{mn}|\le1.3^2\,53^2/8$, $|A_n|\le53^2/(2n(n+1))$, $2|C_n|\le53^2/(2(n+1))$ and the kernel in $B_0$ costs at most $53^2/8$. For $L_n$ use $4\cdot13^2/12$ since $|\omega_{\mathbb C}|>12$ on the needed cells. The trial gradient in $B_0$ is independent of frequency and has zero interpolation error. For $H_\infty$ use also $|\sin\theta|\le1$.

By Cauchy's derivative estimate and the Lagrange remainder the frequency interpolation error is at most
$$
 3000\left(2(B_1-A)/A\right)^6\,5!/5^6.
$$
The product of the six distances on a unit interval is bounded by $5!/5^6$ by bounding distances separately to the nodes on either side. The inverse Bernstein matrices have maximum absolute row sums below 40 and 6. With the node error below $10^{-10}$, the sum of the displayed bound and $40\cdot6\cdot10^{-10}$ is checked below $10^{-7}$ on every cell. The script uses $10^{-7}$ on the diagonal and $2\cdot10^{-7}$ for the product bounds. For $K$ the radial polynomials are bounded by Bernstein coefficients of degree 90 at both mass endpoints after the frequency transform. An additive $0.001$ covers uniform function errors, since the radial Taylor remainder is bounded before conversion and interpolation of the function at each fixed radius uses only the frequency transform.


**Node arithmetic.** The polynomial numerator of $V_0$ uses degree 34. Its uniform error at real nodes is at most $2\cdot64^{35}/(35!)^2<10^{-15}$ by geometric summation. Denominators are enclosed by degree 60 and a geometric tail. The modulus of $H_0$ exceeds one at all nodes as verified. Before multiplication, the coefficient absolute sums of the five weights $X,Y,Z,W,V$ and the two trial polynomials are checked below 3000.

For powers $t^i,t^j$, the kernel is exactly
$$
 {\cal K}_{mnL}(t^i,t^j)=\frac1{4(m+i)(n+j)(L+i+j)}.
$$
`kernels` and `contract` use integer matrix products to evaluate these formulas and the ordinary radial moments. The scale is $P=10^{23}$. Each real polynomial coefficient is approximated with error below $2/P$ (checked with Arb). Each direct integration entry has rounding error at most $2/P$, including differences of two moments. The only nested kernel approximation is $Q_{mn}$. For a fixed $L$ the diagonal kernels are first rounded down in units $1/P$, the coefficients multiplying them are rounded down at that same scale and their matrix product is divided by $P$ rounding down. Its weights before rounding have total sum at most
$$
 \tfrac{1.3^2}2\,(L-5)L^2\le0.845\cdot83\cdot88^2=543125.44.
$$
Indeed $pq(i/j+j/i)\le pi+qj\le L^2$ since $p\le i,q\le j$. Before aggregation there are at most $2(L-5)\le166$ separately rounded contributions to the coefficients. Each diagonal kernel entry is bounded by one. Including the last division gives entry error at most $(543126+166+1)/P<544100/P$. Contraction with the two coefficient vectors costs less than $5\cdot10^{-11}$ from this error, using $3001^2$ for their product of absolute sums. In the symmetric kernel the off-diagonal products are counted twice, already covered by that norm bound.

For clarity, the input polynomial rounding changes each function by at most $70/P$. Together with the Taylor remainder, this changes each weight by less than $2\cdot10^{-15}$. At real nodes the weights are bounded by two by the $K$ check and $|V_0|\le1$. The corresponding bilinear errors are bounded by applying the kernel and moment bounds to one changed factor at a time. A product changes by at most $10^{-14}$ in supremum before applying each normalized moment separately. Count $nt^{n-1}-1$ as a difference of two unit-mass moments. The normalized bilinear forms for $G,Q$ have norm at most one by §5 and the coefficient estimate with $\tau$ above. The other formulas use fewer than 20 such terms with multipliers of modulus at most two after normalization. Their direct entry rounding costs at most $2\cdot3001^2/P$ per term. This gives the claimed $10^{-10}$ node allowance. Remaining enclosures use 192-bit Arb or integers. For the mass subdivision, the only fixed-size integer matrix products have input magnitude $<100\cdot10^{10}$ and nonnegative row sums at most $56^3$, giving a strict signed 64-bit bound. The budget recursion uses Python integers.

**Outcome.** All 215 closed cells in $k$ passed for both directions. There were $178\cdot56+252\cdot24=16016$ mass tests. The smallest recorded lower bound on a pair gap after subtracting the strict allowance was $122856\cdot10^{-10}$. The margin refers only to the certificate. Combining (4), (3) and the phase argument proves strict comparison for each nondisk. The area normalization, the PDE and its integral are translation invariant, so equality occurs precisely for a translated disk.

The proof was developed with OpenAI Codex, including separate AI cross-checks. It is an author-supplied computer-assisted argument. It has not been formalized in a proof assistant or externally reviewed as a full solution. Previous partial results and their priorities are recorded in the accompanying guide.

---

<a id="part-2"></a>

## 2. Certificate map and arithmetic audit

### What the programs establish

Read [the consolidated proof](CONSOLIDATED.md) for the analytic implications. All tests in this submission are author-supplied. In the following table a stem `x` denotes `verify_x.py` and its complete stdout `verify_x-output.txt`. The 27 programs run locally under [replay.py](replay.py). Every closed interval includes its endpoints. The integer frequencies in the logs usually give thousandths of $k=\sqrt{\omega}$, while the mixed low-frequency checks use $\omega$ directly.

| Program stems | Inputs and outputs used |
|---|---|
| conformal | (C6)–(C10), two phase directions, modes 3–95, remaining tail starting at 96, through $\omega=29/4$. |
| stronger, curvature, heat_extra | The lists with the same names certify (18)–(21), §12 and (E1). They give the preliminary perimeter reduction in step 2. |
| coupling, inverse | (D1)–(D9), (I1)–(I10) and inverse.json. Through 10 and 14 respectively. The positivity of the test energy and its conformal change of variables are analytic. |
| tail, angles, contact | (T1)–(T2), heat_extra.json and contact.json. The wall-distance measure can have a terminal atom. No sample of boundary shapes is used. |
| mixedband, mixed2, mixed3 | (B1)–(B19) and the successive trial modifications, bounding the nonlinear and tail costs from 14 to 26. The shifted projections restrict phase, the unshifted projections exclude equality. |
| innerband, outer2 | innerband.json and the real kernel moments. Use (IB1) and the two-point row starting at 64. The crude modulus bound used to constrain $v$ comes directly from the distance identity. |
| hessian, cylinder, bands, extension | Disk recurrence with an enclosing disk at the initial index, the projected coefficient (Cyl3), profile and residual bounds of (E2)–(E6). For the high-frequency closure use the row $d\le0.00025,\ k\ge64$. |
| outer3 | Three lists outer3, outer3_high and outer3_join in JSON. The first supplies the perimeter input of the second. The $K=64$ row of the two-point estimate supplies that of the third. |
| triples, profiles, joint | (T9), (T11)–(T13). The first and third programs use matching bands. The second supplies the four groups of profile ceilings for TABLE in the third. The high row uses analytic mode bounds. |
| outer4 | Six JSON lists. Step 6 of the proof explains the order. The verifier checks the Riccati starting value and barrier, then the spectral and parameter polynomials. |
| inner4_profiles, inner4_g, inner4 | Regenerated JSON of mode ceilings, weighted version of (T9), then graph and finite-rank criterion (R4). The driver compares the regenerated table with the supplied one before the last program reads it. |
| contact4 | (1)–(5) in the main comparison. The implementation details are below. |

### Reading the last program against the formulas

* **Angles and partition.** `cells` stores $1000k$ and $1000D$. `trials` squares the endpoints to obtain $A,B_1$ in $\omega$, uses the complex disk response at their midpoint and fixes each angle on the entire cell. `disk` evaluates $H_2/(8H_0)=q_B$ with the normalizations of §6. The choices in `default` and the binary approximations in `build_trial` select test functions. The tests are re-enclosed after selection and the endpoint constants are reset. Optimality of the search is irrelevant.
* **Mass.** The two endpoints in `trials` test the concavity argument in §2. Its array `f` is $f_n^*$, using the lower mass endpoint in $4\sqrt{1-u}$ and the upper one in $r_0-\sqrt{1-v}$. The fallback parameters implement $\lambda,\beta$ of §4. For a box meeting zero, neither a mass division nor a nontrivial multiplier is used.
* **Radial integrals.** For monomials $t^i,t^j$, the Poisson entry is $1/(4(m+i)(n+j)(L+i+j))$. In `kernels`, XX, ZY and ZZ contribute $A_n,2C_n$ and the kernel part of $B_0$. G adds both ordered Poisson pairings. Q weights the symmetrized diagonal kernels before contraction, with the off-diagonal polynomial products doubled only once. `L0` has rows for the differences $nt^{n-1}-1$ and a last row for the negative unit moment.
* **Signs.** In `contract`, DV minus its last row restores the full $nt^{n-1}dV$ moment. The CV difference already carries $-2\mu\int cV$ from $-\mu B_0$. The last row includes $\sin(\theta)/\omega$ because $V_0(1)=1$. In `prices` the parameters `sig=1, mode=1` implement the descending doubling recursion. `gm, et, qc, corr` are $\Gamma_n,E_n$, the quartic addition before division by $(1-\mu)^2$, and $4mnl I_l$. The signed subtraction from $G$ uses both mass endpoints before taking absolute values.
* **Enclosures.** `interp` takes frequency extrema after the tensor transforms, not at six sample frequencies. `subdivide` gives the nonnegative degree-three subdivision rows before division by the cube of the number of subintervals. `bot` rounds down and `top` rounds up. The integer matrix scale for these rows is $S=10^{10}$. The separate monomial integration scale is $P=10^{23}$. The direct error check uses at most 166 weight roundings before aggregation, not merely the number of final diagonal kernel indices.
* **All outputs.** `budget` uses the already reduced input diagonals at $m,n<l$. It subtracts the reserve for $l$ only after summing every unordered pair with multiplicity one or two. For $n>44$ it uses the three common bounds. Entry 141 is a uniform lower diagonal for $n>140$ with the common reserve already deducted. At $l>140$ an input is at least 71, which is why the last minimum starts there. The tail test is (4) with $\sum1/(mnl)\le10/(141\cdot142)$. The lower bound 122856 in units of $10^{-10}$ applies to the pair margin after subtracting the strict allowance. It is not a lower bound on the physical difference of amplitudes.

### Four additional checks

1. [coverage4.py](coverage4.py) cross-references the saved records, the perimeter JSON files and the actual profile constants in the joint code. It checks both signs, all 215 adjacent cells, the two uses of the perimeter threshold at 22 and 25.5 and the overlap with the analytic range. Run after replay to bind records to computations.
2. [scalars.py](scalars.py) uses fractions to recompute the inverse Bernstein row norms, 17/3 and 503/15, and the conformal mass and interpolation budgets from the rows. The upper bound on interpolation error including nodal error is below $4.934\cdot10^{-8}$.
3. [kernel_audit4.py](kernel_audit4.py) compares all 2,029,019 finite integration entries with exact rational formulas, using common denominators before multiplying the quartic matrices. The largest ceiling of the scaled quartic error is 85,238, below 544,100.
4. [reserves.py](reserves.py) reuses the enclosures and successful parameter choices of the main verifier. It recomputes, from the input arrays, the entire recurrence without taking the original pair margins or reserve values as inputs. With integer entries denoted by upper-case letters, $A_i$ is the current reduced diagonal and $U$ the upper mass bound, all scaled by $S$. The numerator
$$
 D_{ij}=A_iW_j+A_jW_i-2(UY_{ij}+S E)
$$
equals $2S^2$ times the unrounded gap for these bounds. Here $E$ is the rounded strict allowance and $Y,Z$ are the bounds on $q,g$. Each unordered pair consumes the ceiling of
$$
 \frac{(2-{\bf1}_{i=j})U(S-U)Z_{ij}^2}{2SijlD_{ij}}
$$
in integer units at output $l$. The tail uses a minimum over individual smaller inputs. All 16,016 boxes pass this alternative calculation. This cross-check is independent of the reserve arithmetic only.

### Corrections from the working drafts

In [triples §2](triples.md) the Fourier identity for the separated sum uses $\mathrm i$, since each output integrates $e^{-nt}$ to $1/n$. The factor $1/(2j)$ belongs to the integrated squared norm. Both signs combined give a cost at most $\rho_g\sum R^*_{|m|}\beta_m$. The older, looser bound with $2\rho_g$ in (T10) and the allowance (R2) remain sufficient. In [contact4 §6](contact4.md) the pre-aggregation roundings and the two normalized moments have been counted separately. Neither change requires a smaller error budget or an altered numerical witness.

The analytic identities, approximation of nonsmooth convex sections, limiting arguments, continuous interpolation error, and infinite tails remain part of the mathematical proof. Replaying the programs alone does not establish those implications.

---

<a id="part-3"></a>

## 3. A comparison through frequency 29/4 by conformal transplantation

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

### 1. Normalization and a resolvent identity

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

### 2. An estimate of the Dirichlet norm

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

### 3. A torsion constraint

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

### 4. Two angles to test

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

### 5. Scalar inequalities for the modes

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

### 6. Reproducible finite inequalities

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

---

<a id="part-4"></a>

## 4. Explicit global comparison

### 9. An explicit comparison away from the disk

**Theorem 3.** Put $r=P/(2\pi)=1+d$ and $x=k/r$. Each of
$$
 r\ge R_0,\qquad k(r-1)\ge 49/20
$$
implies $|Q_\Omega|<|Q_B|$ at every positive frequency satisfying it. Here $R_0=117/100$. Neither a regularity nor a symmetry assumption is imposed on the convex section.

The main issue is intermediate $x$. We first derive two constraints on the spectral distribution of *every* convex section. These constraints capture the loss of area when a Brownian path must fit inside the section. A list of scalar inequalities then suffices for a continuum of shapes, phases and frequencies. The number of shapes or Dirichlet eigenvalues used as input to the certificate is zero.

Take the positive Dirichlet Laplacian with an orthonormal eigenbasis $\varphi_j$ and eigenvalues $\lambda_j$. In this part write $\mathbb E$ for expectation with weights $|\int_\Omega\varphi_j|^2/\pi$. These sum to one by Parseval. With $y=\lambda_j/k^2$, put
$$
 F_\Omega(k)=i k^2 Q_\Omega/\pi=\mathbb E\frac{1+i y}{1+y^2},
 \qquad H(t)=\mathbb E e^{-t\lambda_j}.
$$
The latter is heat content divided by area. We use the planar Makai bound as in [1], so that $\mathbb E(1/y)\le x^2/6$ [2].

**Heat lemma.** For $s>0$,
$$
 H(s^2)\le 1-\frac{4r}{\sqrt\pi}\,s+2\log(2)\,r^2 s^2,\qquad
 \frac{d^2}{ds^2}H(s^2)\ge0 . \tag{18}
$$

To see this, let $K$ be the convex hull of a Brownian path starting at zero, run to time one with generator $\Delta$. Write $\mathbf E$ for path expectation. With $D=\overline\Omega$, put
$$
 D_s=\{p:p+sK\subset D\},\qquad A(s)=|D_s|.
$$
Convexity of $D$ allows replacing the path by its hull. Brownian scaling and integration over starting points give $H(s^2)=\mathbf E A(s)/\pi$. The heat survival representation follows by solving the killed heat equation with initial value one. After a first boundary hit, immediate crossing of a supporting line follows from the strong Markov property. A hit exactly at the terminal time has probability zero.

First take $D$ a polygon. Its line constraints with unit outer normals $n_i$ and offsets $b_i$ change to offsets $b_i-s h_K(n_i)$, where $h_K(n)=\max_{p\in K}p\cdot n$. Until extinction this gives continuous piecewise quadratic area with derivative
$$
 A'(s)=-\sum_i \ell_i(s)h_K(n_i)=-\int h_{D_s}\,dS_K .
$$
Here $\ell_i$ is the current edge length, zero for an inactive edge, and $S_K$ is boundary length pushed to outer normals. The first equality sums swept strips. Lengths are continuous at changes of active constraints while the section has interior. The second is symmetry of mixed area. Indeed for polygons, expansion of $|U+tV|$ by a common refinement of the normal directions gives a quadratic, whose linear coefficient can be read by sweeping strips at $U$ or, by homogeneity, at $V$. Approximation by polygons gives the general identity. Since $0\in K$, the sets are nested, and this derivative is nonpositive and nondecreasing. Extension by zero after extinction preserves convexity. The square root of $A$ is concave before extinction by Minkowski interpolation and Brunn--Minkowski. Its tangent at zero gives, even after extinction,
$$
 A(s)\le\pi(1-s M)^2,\qquad M=\frac{1}{2\pi}\int h_K(n)\,dS_D(n).
$$
For general $D$ take decreasing circumscribed polygons. Areas of the erosions converge by continuity of measure, and the mixed areas converge by the support-function formula with $S_K$ fixed. This proves both geometric assertions in the limit (before normalization the tangent bound is $(\sqrt{|D|}-s\int h_K\,dS_D/(2\sqrt{|D|}))^2$).

By reflection $\mathbf E h_K(n)=2/\sqrt\pi$ and $\mathbf E h_K(n)^2=2$. The nontrivial improvement over the second moment of a single support is
$$
 \mathbf E M=2r/\sqrt\pi,\qquad \mathbf E M^2\le 2\log(2)\,r^2. \tag{19}
$$
Indeed $C(n\cdot m)=\mathbf E[h_K(n)h_K(m)]$ is convex as a function of the scalar product. Sample at finitely many times using standardized independent Gaussian increments. Each support is the same convex function $f$ of one list of increments, a maximum of linear functions including zero. For lists $X,Y$ with standard marginals and cross covariance $a I$, smooth the maximum by $\epsilon\log\sum_j\exp(L_j/\epsilon)$ for those linear functions. For $-1<a<1$ the joint density obeys $\partial_a p=\sum_j\partial_{X_j}\partial_{Y_j}p$, by direct Gaussian differentiation. Integration by parts gives
$$
 \frac{d^2}{da^2}\mathbf E[f(X)f(Y)]
   =\mathbf E\,\mathrm{tr}(\nabla^2 f(X)\nabla^2 f(Y))\ge0.
$$
The Hessians are positive semidefinite. The smoothed functions have at most linear growth and bounded derivatives of positive orders for fixed smoothing. Continuity at the endpoints follows from coupling $Y=aX+\sqrt{1-a^2}Z$ for independent $Z$. Remove smoothing, then take dense nested samples using path continuity and the integrable squared maximum. Thus $C$ lies below its endpoint chord. As $\int n\,dS_D(n)=0$, averaging the chord gives $(C(1)+C(-1))/2$.

For completeness $C(-1)=4\log 2-2$. Let $U,V$ be the positive and negative maxima of a one-dimensional coordinate up to an independent exponential time of mean one. Scaling gives $\mathbf E UV=C(-1)$. For $a,b>0$, the chance of crossing the upper endpoint $a$ is $e^{-a}$ and that of crossing either endpoint of $(-b,a)$ is $(\sinh a+\sinh b)/\sinh(a+b)$, by solving $f''=f$ with boundary value one. Inclusion-exclusion and integration of the joint tail along $u=a+b$ yield
$$
 \mathbf E UV=2\int_0^\infty(1-e^{-u}-\tanh(u/2))\,du
             =4\log 2-2.
$$
This proves (19), hence (18) by the tangent estimate and convexity. Termwise heat differentiation is valid at every positive time.

### 10. From the heat bounds to a certificate

For any $p>0$ put $u=p^2 y$, $L(u)=e^{-u}$ and $J(u)=(u/2-u^2)e^{-u}$. Equation (18) implies
$$
 \mathbb E L(u)\le 1-2.25675\,p/x+1.387\,p^2/x^2,\qquad
 \mathbb E J(u)\le0. \tag{20}
$$
For the latter multiply the second derivative by $-s^2/4$ at $s=p/k$. The constants follow from $\pi<3.1416$ and $\log 2<0.6935$.

Write $B(k)=|F_B(k)|$. The disk expansion in §3, or [1, §5], yields
$$
 B(k)^2=\frac{\sum_{j\ge0}w_j j/(j+1)}{\sum_{j\ge0}w_j},
 \qquad w_j=\frac{(k/2)^{4j}}{(j!)^2(2j)!}.
$$
Indeed take the squared moduli in $I_2(z)/I_0(z)$ and shift the numerator index by one. Truncating both sums at the same index gives a lower bound. The ratio is increasing in $k$ by the positive covariance of $j$ and $j/(j+1)$.

**Finite comparison.** The certificate proves
$$
 |F_\Omega(k)| < B(\min(R_0 x,x+2)) \qquad (1\le x\le36). \tag{21}
$$
This suffices if $r\ge R_0$ or $kd\ge 49/20$. In the second case with $r<R_0$, $k-x=kd/r>2$.

Let $t=\tan(\arg(F_\Omega)/2)\in[0,1]$. A row of [stronger.json](stronger.json) is $[l,h,j,m,[c,a,\mathrm{pairs}]]$. It applies to the rectangle
$$
 l/1000\le x\le h/1000,\qquad j/1024\le t\le m/1024.
$$
Divide $c,a$ and each weight by $10^7$ in the following formulas. A pair $(b,w)$ assigns weight $w$ to $L(p^2 y)$ for $b>0$, or $J(p^2 y)$ for $b<0$, with $p=|b|/100$. Denote these weights by $A_p,B_p$ respectively, including zero for absent weights. All rescaled coefficients are nonnegative. At the central angle $\phi=2\arctan((j+m)/2048)$ we check for all $y>0$
$$
 \frac{\cos\phi+y\sin\phi}{1+y^2}\le
 c+\frac a y+\sum_p[A_p L(p^2 y)+B_p J(p^2 y)]. \tag{22}
$$
Consequently
$$
 \begin{aligned}
 \left(1-\tfrac12((m-j)/1024)^2\right)|F_\Omega|&
 \le\operatorname{Re}(e^{-i\phi}F_\Omega)\le U(x),\\
 U(x)&=c+a x^2/6+\sum_p A_p(1-2.25675\,p/x+1.387\,p^2/x^2).
 \end{aligned}
$$
Here we used $|2\arctan t-\phi|\le(m-j)/1024$ and (20). On each bisected $x$ interval we compare the maximum of $U$ at the two endpoints (convexity in $1/x$) with the angular prefactor times the disk lower bound at the left endpoint, truncating at 64. This proves (21) once the rectangles cover the stated range.

**Continuous spectral check.** Multiply the right side minus the left side in (22) by $y$ and call the difference $D(y)$. Write
$$
 N=256,\qquad M_*=2+2\sum_p A_p+20\sum_p B_p .
$$
On each octave $[b,2b]$ from $2^{-8}$ through $2^{20}$ we have $D''\le M_*/b$. In fact the absolute second derivative of $y/(1-iy)$ is at most $2/(1+y^2)^{3/2}$. For $yL$ and $yJ$ the second derivatives multiplied by $y$ are, respectively,
$$
 (u^2-2u)e^{-u},\qquad (u-8u^2+13u^3/2-u^4)e^{-u}.
$$
Their absolute values are bounded by 2 and 20, using $\max u^j e^{-u}=(j/e)^j$. The constant and inverse terms give zero after multiplication and two differentiations. We check $D(y)/y\ge M_*/(8N^2)$ at the $N+1$ equally spaced nodes on each octave. The error below the secant is at most $M_* b/(8N^2)$ by the second derivative bound. On $[2^{-16},2^{-8}]$ use step $2^{-16}$. Now $p\le4$, $u\le1/16$, the $yL$ second derivative is nonpositive, and the $yJ$ second derivative is at most $p^2\le16$. Thus $D''\le M_*$, and the same nodal test suffices since $2^{-16}=1/N^2$.

Below the first node use $L\ge1-16y$, $J\ge0$, $a/y\ge a\,2^{16}$ and bound the projection by $\cos\phi+2^{-16}\sin\phi$. Above $2^{20}$ the projection is at most $2^{-20}$, and $u\ge64$ implies $J\ge-10^{-15}$ by $64^2 e^{-64}<10^{-15}$. The verifier checks both tails.

All exponential bounds in [verify_stronger.py](verify_stronger.py) use integer rounding with denominator $10^{15}$. For $u<64$ it brackets $\exp(-u/128)$ by Taylor sums of orders 15 and 16 and squares seven times with outward rounding. For $u\ge64$ it uses the preceding tail bounds. The angle has rational sine and cosine. The disk recurrence uses integer lower and upper bounds with denominator $10^{30}$ before taking the final square root. The code checks coverage and the inequalities directly. The floating point optimizer search_stronger.py (ancillary file `search_stronger.py` omitted) only supplied candidate weights. The [verification record](verify_stronger-output.txt) covers 85 rectangles, 7424 spectral nodes per rectangle, and 581 accepted frequency subintervals across the rectangles.

### 11. The two tails of the comparison

For $0<x\le1$, either hypothesis of Theorem 3 implies $r\ge R_0$ since $kd=x r(r-1)$. By the triangle inequality, Jensen applied to $t/\sqrt{1+t^2}$ and the Makai bound as in [1],
$$
 |F_\Omega|^2\le \frac{x^4}{36+x^4}
 <\frac{R_0^4 x^4}{64+2R_0^4 x^4}\le B(k)^2,
$$
using $35R_0^4>64$ and retaining the first two weights.

Suppose $x\ge36$. Write $\delta$ for wall distance, $\mu=-\Delta\delta$ and $P(t)$ for the perimeter of $\{\delta>t\}$, extended by zero at extinction. As in §7 and [1], the distribution of $\delta$ under $\mu/P$ has survival function $P(t)/P$. This latter function minus $(1-rt)_+$ changes sign only from nonnegative to nonpositive. Indeed $P(t)$ is concave until extinction by Minkowski interpolation and monotonicity and additivity of perimeter. The inradius is at most $1/r$ by integrating the chord to extinction and using the area. The two survival functions have equal integral $1/(2r)$. Integrating their difference against a decreasing exponential gives a nonnegative result. Integration by parts therefore gives
$$
 P^{-1}\int e^{-\alpha\delta}\,d\mu\le r\int_0^{1/r} e^{-\alpha t}\,dt\le r/\alpha .
$$
By the identity in §7 with $\alpha=k/\sqrt2$,
$$
 |F_\Omega|\le |1-2r/z|+\frac{2\sqrt2}{x^2}
 \le 1-\frac{\sqrt2}x+\frac{3.88}{x^2}.
$$
Here $\sqrt{a^2+b^2}\le a+b^2/(2a)$ with $a=1-\sqrt2/x$, $b=\sqrt2/x$.

For the disk let $D=z I_1(z)/I_0(z)$ and $W=D-z+1/2$. The radial energy identity gives $\operatorname{Re}D\ge0$ and integration of the radial equation gives $|D|\le k^2/2$ since $|v_0|\le1$. The Bessel equation gives
$$
 kD'=ik^2-D^2,\qquad kW'=-(D+z-1/2)W-1/4 .
$$
In the second equation the integrating factor from $s$ to $k$ in the solution formula has modulus at most $\sqrt{k/s}\exp(-(k-s)/\sqrt2)$. Starting at $k/2$ gives
$$
 |W(k)|\le \sqrt2 e^{-k/(2\sqrt2)}(k^2/8+k/2+1/2)+1/k<0.03
 \qquad(k\ge36).
$$
Both terms decrease there. The last inequality follows already from $e^{36/(2\sqrt2)}>300000$ by the exponential series. Thus
$$
 B(k)=|(1-1/z)^2-2W/z^2|\ge 1-\sqrt2/k+0.94/k^2 .
$$
Strict comparison follows if $\sqrt2 kd>3.88 r^2-0.94$. For $r\le1.064$ this follows from $kd\ge 49/20$. For $r\ge1.064$, $kd\ge36r(r-1)$ suffices by substitution at $1.064$ and differentiation. This completes Theorem 3.

2. I. Fragalà, F. Gazzola and J. Lamboley, [Sharp bounds for the p-torsion of convex planar domains](https://arxiv.org/abs/1112.5050v1), Theorem 1 at $p=2$, in the normalization used in [1].

---

<a id="part-5"></a>

## 5. A sharper perimeter threshold from the heat curvature

### 12. Strengthening the perimeter threshold to 1.12

**Theorem 4.** For every bounded open convex section of area $\pi$ with $r\ge28/25$, and every positive frequency, the disk has strictly larger amplitude.

It remains after Theorem 3 to consider $1.12\le r\le1.17$. In this range we can strengthen the second inequality of (20). The key is to retain the area of each Brownian hull up to the last scale at which it fits in the section.

Use the notation of §9 and set $a_K=|K|/\pi$. First $\mathbf E a_K=1$. Indeed the planar support function formula for area is
$$
 |K|=\tfrac12\int_0^{2\pi}(h^2-h'^2)\,d\theta,\qquad
 h(\theta)=h_K((\cos\theta,\sin\theta)).
$$
It follows for smooth support functions by the usual normal parametrization and integration by parts. Circular smoothing and addition of small constants pass to the general case by area continuity and $H^1$ convergence. In any fixed direction, the support is attained at the unique time $T$ of the maximum of a one-dimensional Brownian motion almost surely. For uniqueness, two distinct maximizing times would give equal maxima on separated intervals with rational endpoints, an event of probability zero by the independent Gaussian increment in the gap. At a unique maximizer $h'$ equals the perpendicular coordinate there, by differentiating the maximum (or squeezing the difference quotient between nearby supporting points). The perpendicular motion is independent. Time reversal with a sign change gives $\mathbf E T=1/2$, so $\mathbf E h'^2=2\mathbf E T=1$, whereas $\mathbf E h^2=2$. This proves the claim by integration.

For each path let $\tau$ be the extinction scale of the erosion, so $A(s)>0$ exactly for $0\le s<\tau$. Almost surely $0<\tau<\infty$. On this interval
$$
                  A''\ge 2|K|
$$
as measures. For polygons, $D_s\supset D_{s+h}+hK$ and the mixed area derivative in §9 imply $A'(s+h)-A'(s)\ge h\int h_K\,dS_K=2h|K|$. Passage to the limit works on every compact interval before extinction. The second derivative of the zero extension is nonnegative everywhere by convexity. The area tends to zero at extinction, since a nonempty interior at that scale would leave clearance for a further increase. Integrating the strengthened inequality from zero to extinction gives
$$
       a_K\le 2 M u-u^2,\qquad u=1/\tau .
$$
The initial slope is $-2\pi M$, either by the mixed area derivative or by passing to the limit in the integrated polygon inequality.

Put $m=\mathbf E M=2r/\sqrt\pi$. If $d_s=1-2ms>0$ and $\tau\le s$, then
$$
 (M-m)^2-d_s(2Mu-u^2)=(M-m-d_s u)^2+2m d_s u(su-1)\ge0.
$$
It follows from (19) that
$$
 \mathbf E[a_K\,\mathbf 1_{\{\tau\le s\}}]\le
 \frac{(2\log2-4/\pi)r^2}{1-4rs/\sqrt\pi}.
$$
Integrating the inequality for $A''$ against nonnegative smooth compactly supported tests and averaging proves
$$
 \frac{d^2}{ds^2}H(s^2)\ge 2\mathbf E[a_K\,\mathbf 1_{\{\tau>s\}}].
$$
The distributional inequality suffices, since the lower bound after applying the preceding estimate and taking the maximum with zero is continuous, and the heat content is smooth for positive time.

For $z=p/x$ define $\eta(z)=0$ if $2.257z\ge1$, and otherwise
$$
 \eta(z)=\max\left\{0,0.730-\frac{0.115}{1-2.257z}\right\}.
$$
At $s=p/k$ we have $rs=z$. Since $1/1.17^2>0.730$, $2\log2-4/\pi<0.115$ and $4/\sqrt\pi<2.257$, we have proved
$$
        \mathbb E J(p^2 y)\le-\tfrac12 z^2\eta(z). \tag{23}
$$
Thus the upper bound $U(x)$ in §10 can be reduced by $\frac12\sum_p B_p(p/x)^2\eta(p/x)$.

**Verification and coverage.** For $2.25\le x\le17$, the new [certificate](curvature.json) proves $|F_\Omega|<B(1.12x)$ by (22) and (23). In each subinterval $[a,b]$ use the lower bound
$$
 \tfrac12\sum_p B_p(p/b)^2\eta(p/a)
$$
for the reduction, by monotonicity of $\eta$. All other steps are those of §10. The independent [integer verifier](verify_curvature.py) reuses the spectral test of [verify_stronger.py](verify_stronger.py). It checks 61 rectangles and 447 accepted subintervals as recorded in [the run log](verify_curvature-output.txt). The optional search (ancillary file `search_curvature.py` omitted) has no role in verification.

For $x<2.25$, $k^2<(2.25\cdot1.17)^2<29/4$, covered by Appendix A. For $17\le x\le36$, $k\ge1.12x\ge x+2$ and (21) applies. For $x\ge36$ use the last paragraph of §11. This proves Theorem 4.

---

<a id="part-6"></a>

## 6. Heat inequalities from a translated Brownian hull

Zongzheng Zhang, Tsinghua University  
A further comparison for [PC-90962](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605)

**Theorem.** Let $\Omega$ be a bounded open convex planar section of area $\pi$, and $B$ the unit disk. For the zero-trace solution of $(-\Delta+i\omega)u=1$ put $Q_\Omega=\int_\Omega u$. If $r=P(\Omega)/(2\pi)\ge 53/50$, then $|Q_\Omega|<|Q_B|$ at every positive frequency.

We use the [global comparison](global.md), [heat curvature lemma](curvature.md) and [low-frequency theorem](conformal.md). The new estimates concern the entire spectral measure of a convex domain. They impose no condition on the number or orientation of modes. The case $1<r<53/50$ remains subject to the other exclusions in those notes.

### 1. Two additional spectral tests

Use $k=\sqrt\omega$, $x=k/r$ and $y=\lambda/k^2$, where $\lambda$ runs over the positive Dirichlet eigenvalues. Write $\mathbb E$ for the spectral average with weights $|\int_\Omega\varphi_j|^2/\pi$ for an orthonormal eigenbasis, and $\mathbf E$ for Brownian expectation. For $p>0$ put $s=p/k$, $z=rs=p/x$ and $u=p^2y$. Thus
$$
 H(s^2)=\mathbb E e^{-u},\qquad F_\Omega=i k^2 Q_\Omega/\pi=\mathbb E\frac{1+i y}{1+y^2}.
$$
Here $H$ denotes normalized heat content. Alongside $L(u)=e^{-u}$ and $J(u)=(u/2-u^2)e^{-u}$ use
$$
 G_0(u)=(1+u)e^{-u},\qquad G_1(u)=(1+u-2u^2)e^{-u}.
$$
Define the increasing functions
$$
 T(z)=1.129\,z\,\frac{1+z^2}{2+z^2}e^{-1/z^2},
 \qquad U(z)=0.847\,z^3 e^{-1/z^2}.
$$

We claim the simultaneous bounds
$$
\begin{aligned}
 \mathbb E L(u)&\le 1-2.25675z+1.387z^2,\\
 \mathbb E J(u)&\le-\tfrac12\max\{0,(z/r)^2-T(2z)-U(z)\},\\
 \mathbb E G_0(u)&\le 1-1.128375z+T(z),\\
 \mathbb E G_1(u)&\le 1-2.25675z+T(2z).
\end{aligned} \tag{E1}
$$
The first inequality is (20) of the global comparison. The three others exploit the change in area before the last scale at which a Brownian hull fits in the section.

### 2. The pathwise estimates

Let $K$ be the convex hull of planar Brownian motion $B_t$, $0\le t\le1$, started at zero with generator $\Delta$. Use the geometry of Sections 9 and 12. With $D=\overline\Omega$ write
$$
 D_s=D\ominus sK,\quad g(s)=|D_s|/\pi,\quad
 M=V(D,K)/\pi,\quad a=|K|/\pi.
$$
Here $\ominus$ is erosion and $2V(C,K)=\int h_C\,dS_K=\int h_K\,dS_C$ is twice the mixed area. We have $H(s^2)=\mathbf E g(s)$, $\mathbf E M=2r/\sqrt\pi$ and $\mathbf E a=1$. Almost surely $g$ is convex, positive up to a finite extinction scale $\tau>0$ and zero thereafter. On $0\le s<\tau$,
$$
 g'(s)=-2V(D_s,K)/\pi,\qquad g'(0+)=-2M .
$$
The polygon derivative formula in Section 9 extends to this interval by outer approximation. Indeed one can pass to the limit in the integral of the derivative on any compact interval before extinction, using monotone convergence of the convex bodies and boundedness of their support functions. Continuity of the limiting mixed area also follows from the concavity below and right continuity at zero.

Minkowski interpolation gives $(1-t)D_b+tD_c\subset D_{(1-t)b+tc}$ for $0\le t\le1$. The support integral makes $V(D_s,K)$ concave in $s$ before extinction. Therefore $g'$ is convex there. Its derivative $q=g''$ has a nondecreasing representative, and $q\ge2a$ by $D_s\supset D_{s+h}+hK$ and additivity of mixed area. In particular
$$
 g(s)=1-2Ms+\int_0^s(s-v)q(v)\,dv
$$
before extinction. The integral at zero is justified by continuity of $g'$ there and monotonicity of its derivative. The identities and monotonicity give
$$
 \begin{aligned}
 g(s)-\tfrac{s}{2}g'(s)
   &=1-Ms+\int_0^s(s/2-v)q(v)\,dv\le 1-Ms,\\
 g(s)-\tfrac{s^2}{2}g''(s)&\le 1-2Ms .
 \end{aligned}
$$
The first integral is nonpositive by pairing $v$ with $s-v$. The second inequality holds almost everywhere by bounding $q(v)$ by $q(s)$ in the area formula. After replacing the two right sides by their positive parts these inequalities hold distributionally on the entire positive half-line. The extension is continuous at extinction, and any atom of $g''$ there has nonnegative sign. Also $g''\ge 2a\,\mathbf1_{\{s<\tau\}}$ in distributions.

Average against nonnegative smooth compactly supported tests and differentiate $H(s^2)$ with respect to $s$. The two left sides become $\mathbb E G_0$ and $\mathbb E G_1$, and $-s^2(d^2/ds^2)H(s^2)/4=\mathbb E J$. To control the last expression, the area formula and $q\ge2a$ give $a\tau^2\le2M\tau-1$. If $\tau\le s$, set $v=s/\tau\ge1$. Then
$$
 s^2a\le2Ms\,v-v^2\le (2Ms-1)_+ +(Ms-1)_+^2,
$$
by maximizing the quadratic on $v\ge1$. This last bound also holds with $s^2 a\,\mathbf1_{\{\tau\le s\}}$ on the left for every path.

### 3. Centering the path at half its endpoint

Put $d\nu=dS_D/(2\pi r)$. This is a probability measure on the unit circle and $\int n\,d\nu(n)=0$. Translating $K$ by $-B_1/2$ leaves its mixed area unchanged, so
$$
 M/r=\int\big(h_K(n)-B_1\cdot n/2\big)\,d\nu(n).
$$
By Jensen's inequality the expectation of any convex function of $M/r$ is bounded above by its expectation for the single random variable
$$
 W=\max_{0\le t\le1} X_t-X_1/2,
$$
where $X$ is one coordinate of the motion. We use this for positive parts and their squares.

The density of $W$ on the positive half-line is $4w^2e^{-w^2}/\sqrt\pi$. To check it, write $f(b)=e^{-b^2/4}/(2\sqrt\pi)$. By reflection, the density in $b$ of an endpoint $b$ with maximum at most $m$ is $f(b)-f(2m-b)$ for $m\ge\max(0,b)$. Differentiate in $m$, set $w=m-b/2$ and integrate $2w f(2w)$ over $-2w\le b\le2w$.

For $z>0$ direct integration now gives
$$
\begin{aligned}
 \mathbf E(z W-1)_+
   &=2z e^{-1/z^2}/\sqrt\pi-\operatorname{erfc}(1/z)\le T(z),\\
 \mathbf E(z W-1)_+^2
   &=(1+3z^2/2)\operatorname{erfc}(1/z)-z e^{-1/z^2}/\sqrt\pi\le U(z).
\end{aligned}
$$
Indeed integration by parts in the Gaussian tail gives
$$
 \frac{2b}{1+2b^2}\frac{e^{-b^2}}{\sqrt\pi}
 \le\operatorname{erfc}(b)\le\frac{e^{-b^2}}{b\sqrt\pi}\qquad(b>0).
$$
Apply these estimates to $Ms=zM/r$, use $(1-v)_+=1-v+(v-1)_+$ and $\mathbf E M=2r/\sqrt\pi$, and substitute into the three inequalities of Section 2. The bounds $1.128375<2/\sqrt\pi<1.129$ and $1.5/\sqrt\pi<0.847$ suffice. Taking also $\mathbb E J\le0$ proves (E1). Distributional inequalities here give pointwise bounds since the final expressions are continuous for $s>0$.

### 4. A finite certificate for continuous parameters

For $1.06\le r\le1.12$ and $2.4\le x\le40$ the [certificate](heat_extra.json) proves
$$
 |F_\Omega|<B(rx),\qquad B(k)=|F_B(k)|.
$$
Here the $B$ without a time subscript denotes the disk response. The proof follows Section 10 of the global comparison with two additional functions and the strengthened bound on $J$. The [verifier](verify_heat_extra.py) imports the spectral nodes and integer exponential enclosure from [verify_stronger.py](verify_stronger.py). Use Python 3.10 or newer with assertions enabled.

    python -I -B verify_heat_extra.py

**Weights and coverage.** A row $[l,h,j,m,c,a,\mathrm{terms}]$ applies on $[l,h]/1000$ in $x$ and $[j,m]/1024$ in $\tan(\arg(F_\Omega)/2)$. The verifier partitions the $x$ axis at all row endpoints and checks that the angular intervals tile $[0,1]$ on each closed subinterval. Write $\phi=2\arctan((j+m)/2048)$ and divide $c,a$ and the term weights by $Q=10^7$. Each term $[i,b,w]$ uses the function $f_i=L,J,G_0,G_1$ in that order, starting at index zero, with $p=b/100\in[0.1,4]$. The weights are positive, $c>0$ and $a\ge0$. As in (22) the first test is
$$
 \frac{\cos\phi+y\sin\phi}{1+y^2}\le c+a/y+\sum w f_i(p^2 y)\qquad(y>0).
$$

**Between spectral nodes.** Put $D(y)$ equal to $y$ times the difference of right and left sides. In the interpolation proof of Section 10 take
$$
 M_*=2+\sum w C_i,\qquad (C_0,C_1,C_2,C_3)=(2,20,3,36).
$$
For $f=G_b$, $b=0,1$, the expression $y(d^2/dy^2)[y f(p^2y)]$ equals
$$
 [-(3+12b)u^2+(1+12b)u^3-2bu^4]e^{-u}.
$$
The bound $\max_{u\ge0}u^j e^{-u}=(j/e)^j$ gives the last two constants. These derivatives are nonpositive for $u\le1/16$. Consequently $D''\le M_*/b$ on every octave $[b,2b]$ between $2^{-8}$ and $2^{20}$ and $D''\le M_*$ on $[2^{-16},2^{-8}]$. The test $D(y)/y\ge M_*/(8\cdot256^2)$ at the shared 7424 nodes covers each secant error as in Section 10.

For $y\le2^{-16}$ use $J\ge0$, $L\ge1-u$, $G_0\ge1-u^2/2$ and $G_1\ge1-5u^2/2$. The last two follow by integrating $G_0'=-uL$ and using $G_1=G_0-2u^2L$. Evaluate each decreasing lower bound at $y=2^{-16}$ and compare with $\cos\phi+2^{-16}\sin\phi$. For $u\ge64$ the possibly negative $J,G_1$ are bounded below by $-10^{-15}$ since $2u^2 e^{-u}\le8192e^{-64}$. This applies in particular for $y\ge2^{20}$, where the projection is at most $2^{-20}$. All lower enclosures of the kernels use integer arithmetic, multiplying negative coefficients by upper enclosures of the exponential.

**Frequency and perimeter.** Upon spectral averaging, the projected left side is at least $(1-(m-j)^2/(2\cdot1024^2))|F_\Omega|$. On a candidate frequency interval $[v_0,v_1]$ and a perimeter interval $[r_0,r_1]$ use (E1) and $\mathbb E(1/y)\le x^2/6$. Bound the $T,U$ terms using $z=p/v_0$ and bound $(z/r)^2$ below by $(p/(v_1r_1))^2$. The remaining terms form a convex function of $1/x$, a sum of a constant, a linear term and nonnegative multiples of $x^{-2}$ and $x^2$. The larger of its two endpoint values is an upper bound. The verifier requires the resulting total to be strictly less than the angular prefactor times $B(r_0v_0)$. The disk lower bound truncates the ratio of positive series at index 64 as in Section 10, with denominator $10^{30}$ during the recurrence. Every operation in the remaining comparison is rational, including the upper enclosures of the exponentials in $T,U$. A row is bisected in $x$ until the two perimeter intervals $[1.06,1.07]$ and $[1.07,1.12]$ both pass. Strict positivity is required after rounding the gap down in units of $10^{-15}$.

The [verification output](verify_heat_extra-output.txt) gives the margins and counts. The exploratory search program (ancillary file `search_heat_extra.py` omitted) uses floating-point linear programming only to find candidate rows. No numerical optimizer is used by the verifier.

### 5. Remaining ranges of the theorem

For $r\ge1.12$ use Theorem 4. For $1.06\le r\le1.12$ and $x<2.4$, the frequency satisfies $\omega<(2.4\cdot1.12)^2<29/4$, so Appendix A applies. For $x>40$, $k(r-1)=xr(r-1)>40\cdot1.06\cdot0.06>5/2$, covered by Theorem 3. The finite comparison handles both endpoints, proving the theorem.

---

<a id="part-7"></a>

## 7. A comparison for every convex section through frequency 10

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

### 1. A split by torsional rigidity

Put $T=Q_\Omega(0)$, $\mathcal T=T/\pi$, $r=P(\Omega)/(2\pi)$.
We may suppose $r<1.12$ by Theorem 4 of §12. The threshold in this note
is $\mathcal T_*=0.1064$. If $\mathcal T\le\mathcal T_*$, we use the
spectral comparison in §§2–3 below. In the other case (C7) gives
$\mu<0.267$ for the map normalized at a point of maximum conformal radius.
The conclusion then follows from §§4–6. In particular there is no
small-deformation hypothesis on the section.

### 2. Reduction of the first case to one frequency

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

### 3. A spectral majorant at the endpoint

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

### 4. Keeping the coefficient interactions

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

### 5. A triangular bound for the third degree terms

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

### 6. The finite frequency checks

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

---

<a id="part-8"></a>

## 8. Restoring phase information in the conformal estimate

A further comparison for PC-90962 by Zongzheng Zhang, Tsinghua University. This uses Appendix A of [the supplement](conformal.md).

**Proposition.** For any integer $n\ge3$ and any complex $b$ with $0<|b|\le 1/n^2$, the convex section
$$
 \Omega=\{(\zeta+b\zeta^n)/\sqrt{1+n|b|^2}:|\zeta|<1\}
$$
has strictly smaller flow amplitude than the disk for $0\le\omega\le49$. The conclusion is uniform over the full indicated ranges of amplitude, frequency and integer mode. The theorem does not treat arbitrary mixtures of modes.

The maps are injective since their derivatives have positive real part. They have area $\pi$ by integration. Convexity follows from positivity of $\operatorname{Re}(1+\zeta F''/F')$ for $|\zeta|<1$, since with $v=nb\zeta^{n-1}$ the expression is the real part of $(1+nv)/(1+v)$, positive for $|v|<1/n$. Equivalently, the tangent angle of the image of every interior concentric circle increases strictly with total increment $2\pi$. The images exhaust the section. The boundary is not circular, since a conformal map onto a disk with vanishing second derivative at zero must be affine by the disk automorphism formula.

### A general variational correction

Use the notation $D,w,H,\rho,W,V,X,Y$ of Appendix A. The following strengthens (C2) for any conformal map considered there. For every real zero-trace test function $\psi$,
$$
 \operatorname{Re}(e^{i\theta}[vHw])
 \le E(WH+\omega\rho\psi)-2[VH\psi]+[|\nabla\psi|^2].        \tag{P1}
$$
Indeed subtract the left side from the right side. Since $DX=WH+\omega\rho Y$ and $DY=VH-\omega\rho X$, the difference is
$$
 [|\nabla(Y-\psi)|^2]+E(\omega\rho(Y-\psi)) .
$$
Thus taking $\psi=0$ loses a nonnegative term. Keeping a nonzero imaginary component is useful even for perturbations of arbitrarily small amplitude. Estimate (P1) is an exact upper bound for every choice, so choosing a coefficient by a numerical heuristic does not assume that coefficient is optimal.

### Reduction to a cubic in the amplitude parameter

Rotate so that $b>0$. Write $m=n-1$, $t=|\zeta|^2$, $\alpha=\arg\zeta$, $\mu=n b^2/(1+n b^2)$, $c=\sqrt{n\mu(1-\mu)}$. Thus $0<\mu\le1/(1+n^3)$. Define
$$
 P=1-t,\quad M=nt^m-1,\quad Z=t^m P,\quad
 H=\mu M+2c t^{m/2}\cos(m\alpha).
$$
These formulas require no assumption that zero maximizes the conformal radius. Only the area normalization and the explicit map are used.

Choose $\psi=2c d\,t^{m/2}P\cos(m\alpha)$ for a real $d$, and set $e=\omega d$. Define
$$
 K_n(t^i,t^j)=\frac1{4(n+i)(n+j)(n+1+i+j)},\qquad
 K_n[f]=K_n(f,f)
$$
by bilinear extension. For $t^{(n-1)/2}f(t)\cos((n-1)\alpha)$, the energy $E$ equals $K_n[f]/2$ when $n>1$, or $K_1[f]$ when $n=1$. This follows by applying the inverse Laplacian to each monomial. For angular frequency $m$ the image of $t^{m/2+j}\cos(m\alpha)$ is $t^{m/2}(1-t^{j+1})\cos(m\alpha)/(4(j+1)(m+j+1))$. In particular $K_n[1]=1/(4n^2(n+1))$.

The three angular components of $WH+\omega\rho\psi$ have radial coefficients
$$
 \mu(MW+2n(1-\mu)e Z),\quad
 2c(W+e P(1+\mu M)),\quad 2c^2 eP,
$$
at frequencies $0,m,2m$ after factoring out $t$ to the corresponding half frequency. The gradient energy of $\psi$ is $2c^2d^2\cdot4/(n+1)$. Thus (C1) and (P1) yield
$$
 \frac{\operatorname{Re}(e^{i\theta}(Q_B-Q_\Omega))}{\pi\mu}\ \ge\ S_n(\mu)
$$
with
$$
 \begin{aligned}
 S_n(\mu)={}& L_n-\mu K_1[MW+2n(1-\mu)e Z]\\
 &-2n(1-\mu)\left(K_n[W+eP(1+\mu M)]+\frac{4d^2}{n+1}-2dJ_n\right)\\
 &-2n^2\mu(1-\mu)^2 e^2 K_{2n-1}[P],\\
 J_n={}&\int_0^1 t^{n-1}(1-t)V(t)\,dt.
 \end{aligned}                                               \tag{P2}
$$
Here $L_n$ is exactly the quantity in (C9). This is a polynomial of degree at most three in $\mu$.

For $n\ge7$ choose $d=0$. Since $|W|\le1$ and $\int_0^t|M|\,du\le t+t^n\le2t$, the radial integral formula $K_1[f]=\int_0^1(\int_0^t f)^2\,dt/(4t)$ gives $K_1[MW]\le1/2$. Therefore a sufficient expression for positivity in this case is
$$
 L_n-2nK_n[W]-\frac1{2(1+n^3)}.                              \tag{P3}
$$
For $n\ge64$ use $L_\infty-1/128-1/(2\cdot64^3)$, by the estimate of $L_n-L_\infty$ in Appendix A and $K_n[W]\le K_n[1]$.

### Interval check

The comparison up to $29/4$ follows already from Appendix A. If an equality occurs at a higher frequency, the energy identity and Cauchy--Schwarz give $\sin\theta_\Omega\ge\omega |Q_B|/\pi$. It suffices, by the same endpoint-direction argument as in (C8), to prove strict positivity at
$$
 \theta=\tfrac12(\theta_B+\arcsin(\omega |Q_B|/\pi)),\qquad
 \theta=\tfrac12(\theta_B+\pi/2) .
$$
These directions are fixed by the frequency and so are independent of $\mu$. The strict bounds would preclude equality, hence also reversal by continuity.

The verifier verify_modes.py [verify_modes.py](verify_modes.py) uses a slightly wider angle interval so the two test directions can stay fixed over a block $[a,b]$. The blocks have endpoints $29/4,8,9,\ldots,49$. Compute $\theta_*=\theta_B((a+b)/2)$ and $\epsilon=(b-a)/(2a)$. The two test angles are
$$
 (\theta_*-\epsilon+\arcsin B(\sqrt a))/2,\qquad
 (\theta_*+\epsilon+\pi/2)/2.
$$
Here $B(k)=k^2|Q_B(k^2)|/\pi$ as in §10, increasing in $k$. Also $|\theta_B'|\le1/\omega$ since $|Q'_B|\le\int|u_B|^2\le|Q_B|/\omega$ by spectral expansion. Thus the enlarged interval contains the required directions throughout the block. Its length is less than $\pi$, so strict projection bounds at both endpoints suffice. For $n=3$ set $-1000d$ to 20, 16 or 12 as the right endpoint is at most 31, between 31 (exclusive) and 39, or above 39. For $n=4,5,6$ use $-1000d=13,9,6$ respectively.

At each frequency node, evaluate (P2) at fractions $0,1/3,2/3,1$ of the full $\mu$ range, giving values $a_0,a_1,a_2,a_3$. Put $u=27a_1-8a_0-a_3$, $v=27a_2-a_0-8a_3$. The four coefficients in the degree three Bernstein basis are $a_0,(2u-v)/18,(2v-u)/18,a_3$. Positivity of all coefficients with a common margin gives the same margin on the full range. For (P3) and the infinite tail there is no free parameter left.

**Interpolation in frequency.** At fixed $\mu,\theta,d$, the absolute second derivative in $\omega$ of each tested expression is at most $1/2$. In fact the Dirichlet resolvent has sup norm at most $1/4$, by integrating the heat semigroup in absolute value and using disk torsion. Thus $v$ and its first two derivatives have sup bounds $1,1/4,1/8$ by its equation with constant boundary value. For $u_B$ they are $1/4,1/16,1/32$. This bounds the second derivative of $u_B(1+v)$ by $1/8$ and that of $L_n$ by $1/4$.

For the remaining terms use the positive kernel bound $|K_n(f,g)|\le K_n[1]\|f\|_\infty\|g\|_\infty$. For $3\le n\le6$, the first argument inside square brackets in (P2) has bounds $17,1.5,0.625$ for its value and two derivatives. The second has bounds $2.2,0.28,0.125$, since $|e|\le1$, $|d|\le0.02$, $|M|\le5$ and $\mu\le1/28$. Therefore the absolute contributions of the two squared norms to the second derivative are at most
$$
 \frac{1.5^2+17(0.625)}{112},\qquad
 \frac{2(0.28^2+2.2(0.125))}{24}.
$$
The $J_n$ term contributes at most $4n|d|/(8n(n+1))$ and the last term less than $0.001$. These bounds give the stated $1/2$, and the other modes are easier by (P3). For mesh $1/32$, the interpolation error is at most $1/16384$. This argument interpolates the actual expression at each fixed $\mu$. It needs no derivative bound on Bernstein coefficients.

**Series and rounding.** The verifier uses python-flint 0.9.0 at 112-bit midpoint precision with Arb error bounds. The functions $H_j$ of Appendix A are evaluated to degree 42 for the disk response and rotation. Since $\omega/4\le12.25$, the tail is bounded by
$$
 \frac{12.25^{43}}{(43!)^2(1-12.25/44^2)}<10^{-50}.
$$
The mode kernels use the same multiplication rules as Appendix A with degree 21. In the notation there, the numerator polynomial $P(t)$ differs from the exact numerator by at most $12.25^{22}/((22!)^2(1-12.25/23^2))<10^{-18}$. As $|\xi|\le1$, each of $W,V$ has error below $10^{-18}$. In the expression for $g$ each rotated series value has modulus at most one before truncation. The resulting error in $g$ is below $2\cdot10^{-18}$ since $\omega\ge29/4$. The bounds on the kernel arguments above and $K_n[1]\le1/8$ show errors below $10^{-14}$ per value of (P2), (P3) and the tail test, even using $2n\le126$ in (P3). The Bernstein conversion has maximum absolute row sum below 7. The program requires every lower bound to exceed $1/16384+10^{-10}$, so both truncation and interpolation are covered. The matrix is only a way to group the bilinear monomial sums by total power before interval evaluation.

See the verification log [verify_modes-output.txt](verify_modes-output.txt). This argument is a local research extension. General conformal maps introduce further angular interactions in both $\rho\psi$ and $WH$. Those terms still need a simultaneous estimate before one can draw a conclusion for all convex sections.

---

<a id="part-9"></a>

## 9. A reciprocal-derivative test and a comparison through frequency 14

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

### 1. A spectral comparison and an angle bound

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

### 2. A conformal coefficient constraint from perimeter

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

### 3. A test function for arbitrary mixtures of modes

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

### 4. Explicit bounds for products of signed weights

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

### 5. Directions, interpolation and verification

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

---

<a id="part-10"></a>

## 10. A frequency-perimeter bound by projection at exit

Zongzheng Zhang, Tsinghua University  
Continuation for [Physics Commons PC-90962](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605)

**Theorem.** Let $\Omega$ be a convex section of area $\pi$, with
$r=P/(2\pi)$, $d=r-1$, $k=\sqrt\omega$ and $x=k/r$. Then
$$
 k d\ge 5/4\quad\Longrightarrow\quad |Q_\Omega|<|Q_B|.
$$
By [the perimeter theorem](heat_extra.md) it suffices to consider
$r<1.06$. Hence $k\ge125/6$, $x\ge(125/6)/1.06$. All the elementary
numerical constants used here are checked in [verify_tail.py](verify_tail.py).

### 1. Projecting before taking absolute values

Use the notation of [the stability note, Section 7](proof.md).
Let $s=i\omega$, $z=k e^{i\pi/4}$, $F=sQ_\Omega/\pi$, $v=1-su_\Omega$,
$h$ be wall distance, $\rho$ the inradius and $\mu=-\Delta h$.
For the probability measure $d\mu/P$ the variable
$t=kh/\sqrt2$ lies in $[0,T]$ with $T=k\rho/\sqrt2$.
Write $L=x/\sqrt2$. We have
$$
 T/L=r\rho>0.74,\quad T>10,\qquad \mathbb E_{\mu/P}t=L/2 .
$$
In fact $\{h>y\}$ plus the disk of radius $y$ is contained in $\Omega$.
Perimeter monotonicity and additivity imply $P(y)\le P-2\pi y$
for $0<y<\rho$, where $P(y)$ is the inner perimeter. Integrating gives
$1\le 2r\rho-\rho^2$ and $r\rho\ge r/(r+\sqrt{r^2-1})$.
The mean follows from the survival function $P(y)/P$ of $h$.

By Section 7 and the exponential integral bound of [Section 11](global.md),
$$
 F=1-\frac{2r}{z}+\frac1{\pi z}\int v e^{-zh}\,d\mu,\qquad
 |F-(1-2r/z)|\le 2\sqrt2/x^2 .
$$
The spectral formula gives $\phi=\arg F\ge0$. By the last bound,
$$
 \phi\le\tan\phi\le
 \frac{\sqrt2/x+2\sqrt2/x^2}{1-\sqrt2/x-2\sqrt2/x^2}<0.09 .
$$
Thus, with $\chi=\pi/4+t+\phi$ and $f=e^{-t}\operatorname{Re}(e^{-i\chi}v)$,
$$
 |F|\le |1-2r/z|+\frac2x\mathbb E_{\mu/P}f.                 \tag{T1}
$$

### 2. A one-dimensional upper bound

Start Brownian motion of generator $\Delta$ at the point in question.
If $\tau$ is its first exit time, $v=\mathbf E e^{-i\omega\tau}$.
This follows by stopping the bounded martingale given by the interior
equation $\Delta v=i\omega v$ with continuous boundary value one,
first in compact subdomains, then at exit. The exit time is finite
almost surely since the domain is bounded. Convexity provides a
supporting line at distance $h$. If $Y$ is $\omega$ times its first
hitting time, $\omega\tau\le Y$ and reflection gives
$$
 \mathbf P(Y\ge b)=\operatorname{erf}(t/\sqrt{2b}),\qquad b>0 .
$$
For a cell $\ell\le t\le h_1$ of width $1/500$ up to $1.8$, put
$u=\pi/4+\ell$, $c=\pi/4+h_1+0.09$, $y_j=ju/64$.
Then $u\le\chi\le c$ and $u+c<2\pi$.
For $0\le y\le u$, exceeding the level $\cos y$ requires
$Y\ge 2\pi-c-y$. Bounding the contribution between levels
$\cos y_j$ and $\cos y_{j-1}$ by its height times the probability of
exceeding the lower level yields
$$
 \mathbf E\cos(\chi+\omega\tau)\le
 S=\cos u+\sum_{j=1}^{64}(\cos y_{j-1}-\cos y_j)
 \operatorname{erf}\left(\frac{h_1}{\sqrt{2(2\pi-c-y_j)}}\right).
$$

Independently the circular average of $v$ at radius $h$ about the
starting point is $I_0(zh)$ times its central value. This follows
from the radial equation at smaller radii and continuity. Since
$|v|\le1$,
$$
 |v|\le |I_0(zh)|^{-1}\le (1+t^4/8)^{-1/2}=:b(t).
$$
Indeed the product series for the squared modulus has terms
$(kh/2)^{4j}/((2j)!(j!)^2)$, by taking the middle coefficient
in $(1-X)^{2j}(1+X)^{2j}$. Keep the first two.

Define $g$ on cells of width $1/500$ from $0$ to $6$ by the constant
$e^{-\ell}\min(b(\ell),S)$ through $1.8$, and $e^{-\ell}b(\ell)$
thereafter. Beyond $6$ take $g(t)=e^{-t}b(6)$. All finite $S$ are
positive as checked by the verifier. We may at all points cap this
majorant by $e^{-t}$. Thus $f\le g$, $0\le g\le e^{-t}$.
All finite cell bounds in the verifier use the uncapped values.

### 3. Averaging over inner parallel curves

Set $A=0.462$. For every $0\le a\le T-1$ we claim
$$
                  \int_a^T g(t)\,dt\le A(1-a/T)^2 .        \tag{T2}
$$
For $0\le a\le1$ the verifier sums the rectangular bounds from the
left endpoint of the cell containing $a$ to infinity and checks the
right side at its right endpoint with $T=10$. The cell ending at $1$
includes $1$. For $1\le a\le T-1$, use $e^{-a}$ as an integral bound.
The maximum of $e^{-a}/(1-a/T)^2$ occurs at an endpoint by log
convexity. Both $e^{-1}/0.9^2$ and $T^2 e^{1-T}\le100e^{-9}$ are
less than $A$.

The law of $t$ is a mixture of uniform laws on $[a,T]$, including
a possible point mass at $a=T$. Indeed its survival function is
concave before $T$ by concavity of inner perimeter as in Section 11.
Thus the density $p$ there is nondecreasing. A mixing mass $Tp(0+)$
at zero and the measure $(T-a)\,dp(a)$ on $(0,T)$ reproduce this
density by integration, with the possible atom at $T$ added separately.
There is no mass at zero. If $a$ has the mixing law, then
$\mathbf E(a+T)=L$ by the mean identity. By (T2) the conditional
mean of $g$ is at most $A(T-a)/T^2$ when $a\le T-1$, and at
most $e^{1-T}$ otherwise. Hence
$$
 L\mathbb E_{\mu/P} f\le A\frac{L(2T-L)}{T^2}+Le^{1-T}
 < A+0.002=0.464 ,
$$
using $L<T/0.74$. No boundary regularity is needed.

### 4. Comparison with the disk

For clarity we extend the disk estimate of Section 11 down to
$k\ge125/6$. Its Riccati remainder $W=D-z+1/2$ satisfies $|W(1)|\le2$.
Integrating the equation there from $1$ and splitting at $k/2,4k/5$
gives
$$
\begin{aligned}
 |W(k)|&\le2\sqrt k\,e^{-(k-1)/\sqrt2}
   +\int_1^k\frac{\sqrt k}{4s^{3/2}} e^{-(k-s)/\sqrt2}\,ds\\
 &\le 2\sqrt k\,e^{-(k-1)/\sqrt2}
 +\frac{\sqrt{2k}}4e^{-k/(2\sqrt2)}
 +\frac1k e^{-k/(5\sqrt2)}
 +\frac{\sqrt2}{4k}(5/4)^{3/2}<0.03 .
\end{aligned}
$$
Each summand decreases in this range. Thus $|F_B|\ge
1-\sqrt2/k+0.94/k^2$ as before. By (T1) and
$1/(1-\sqrt2/x)<1.078$,
$$
 |F|\le1-\sqrt2/x+(1.078+2\sqrt2\cdot0.464)/x^2 .
$$
Since $1.06^2(1.078+2\sqrt2\cdot0.464)-0.94<5\sqrt2/4\le
\sqrt2 k d$, strict comparison follows. The [run record](verify_tail-output.txt)
uses 112-bit Arb balls with python-flint 0.9.0 and assertions enabled.

---

<a id="part-11"></a>

## 11. A common angular cover for all the heat projections

Zongzheng Zhang, Tsinghua University  
Final refinement in this research note for [PC-90962](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605)

**Theorem.** For a convex section of area $\pi$ write $r=P/(2\pi)$,
$d=r-1$, $k=\sqrt{\omega}$ and $x=k/r$. Each of the following
conditions suffices for strict comparison with the unit disk.
$$
\begin{array}{ll}
 r\ge1.055 & \text{at every frequency},\\
 r\ge1.030 & \omega\ge55,\\
 r\ge1.020 & 107\le\omega\le1156,\\
 kd\ge0.285 & \omega\le576 .
\end{array}
$$
The proof uses no hypotheses on regularity or angular frequencies.

### 1. Reusing a direction outside its original rectangle

Run [the heat verifier](verify_heat_extra.py) first, then
[the angular verifier](verify_angles.py) on the same
[integer rows](heat_extra.json). As proved in [the heat note](heat_extra.md),
the scalar part of each row is valid for all $y>0$. Its validity
does not refer to a particular frequency interval. Thus at each $x$
all 80 directions can be used at once.

In the notation of that note, consider the row with angle indices
$j,m$. It bounds the projection of $F=i\omega Q_\Omega/\pi$
onto the direction $\phi_i=2\arctan b_i$, $b_i=(j+m)/2048$.
Let $U_i$ be a simultaneous upper bound for this projection over a
frequency cell and $B_*$ a positive lower bound on the modulus for
the disk. Write $\arg F=2\arctan b$ with $0\le b\le1$ by the spectral
formula. The direction proves $|F|<B_*$ whenever
$$
          2B_*(b-b_i)^2 < B_*-U_i ,
$$
since $\cos(2\arctan b-2\arctan b_i)\ge1-2(b-b_i)^2$.
Indeed a failure would contradict the projection bound, as the
cosine is nonnegative on this angular range. Taking the union of
these intervals lets the angles of transition between the projections
vary with the frequency cell.

### 2. Exact bounds and coverage

Only $r\le1.06$ needs to be considered. On a cell
$x\in[\ell,h]$, let $z_-=p/h$, $z_+=p/\ell$, with $p$ equal to
the integer in the row divided by 100. For the four kernels
$L,J,G_0,G_1$ use the following upper bounds from (E1) of the heat note.
$$
\begin{aligned}
 L &: 1-2.25675 z_-+1.387 z_+^2,\\
 J &: -\tfrac12\max\{0,(z_-/1.06)^2-T(2z_+)-U(z_+)\},\\
 G_0 &: 1-1.128375 z_-+T(z_+),\\
 G_1 &: 1-2.25675 z_-+T(2z_+).
\end{aligned}
$$
Here the bounds refer to spectral averages. Use $h^2/6$ for the
average of $1/y$. With the constant and nonnegative weights in the
row this gives $U_i$. The verifier uses the same exponential
enclosures as before with upward rounding of each upper bound at
scale $10^{15}$. For the negative terms the positive quantities
being subtracted are rounded down. The disk lower bound at the
smallest allowed $k$ uses the same positive series truncated at 64
as in the heat note.

For precision, $D=10^{22}B_*$ and $u_i=10^{22}U_i$ are integers.
Use $H=2^{24}$. For $u_i<D$, take a closed interval centered at
$H b_i$ with integer radius
$$
     \left\lfloor\sqrt{
      \left\lfloor\frac{(D-u_i)H^2-1}{2D}\right\rfloor}\right\rfloor .
$$
This guarantees strict comparison throughout the interval for $Hb$,
including both endpoints. The verifier sorts the intervals and
requires them to cover the full real interval $[0,H]$. If the union
falls short, it splits the frequency cell with both children including
the splitting point. The [verification record](verify_angles-output.txt)
checks all of the following cases.
$$
\begin{array}{c|c}
 x & \text{lower bound required on } k\\ \hline
 {[3.5,7]} & \min(1.055x,x+0.27)\\
 {[7,10]} & \min(1.030x,x+0.27)\\
 {[10,24]} & \min(1.020x,x+0.27)\\
 {[24,34]} & 1.020x\\
 {[34,41]} & 1.030x
\end{array}
$$
Each lower bound is increasing, so its value at $\ell$ suffices.

To deduce the stated theorem we may take $\omega>14$ by
[the reciprocal-derivative result](inverse.md), hence $x>3.5$.
If $r\ge1.055$, the table applies up to $x=41$ and then
$kd=xr(r-1)>1.25$ by direct multiplication. Now take $r<1.055$.
For $\omega\ge55$ one has $x>7$, and for $r\ge1.030$ the same
argument applies since $41\cdot1.03\cdot0.03>1.25$.
Both uses of $1.25$ invoke [the exit-time estimate](tail.md).
It remains to consider $r<1.030$ when $\omega\ge55$.
Here $107\le\omega\le1156$ gives $10<x\le34$.
Finally $\omega\le576$ implies $x\le24$, and for $r<1.055$
the condition $kd\ge0.285$ gives $k-x=kd/r>0.27$.
This proves the four claims.

---

<a id="part-12"></a>

## 12. Real shifts and the perimeter at a possible contact

Zongzheng Zhang, Tsinghua University  
Further comparison for [PC-90962](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605)

**Theorem.** Let $\Omega$ be a bounded open convex planar domain of area $\pi$, and $B$ the unit disk. Denote the integral of the zero-trace solution of $(-\Delta+i\omega)u=1$ by $Q_\Omega$. Then
$$
 r=\frac{P(\Omega)}{2\pi}\ \ge\ 1.04
 \quad\Longrightarrow\quad
 |Q_\Omega(\omega)|<|Q_B(\omega)|\qquad(\omega\ge0).
$$
The comparison also holds under any of the following conditions, where $k=\sqrt\omega$.
$$
\begin{array}{ll}
 r\ge1.030 & k\ge 5.5,\\
 r\ge1.020 & 6.3\le k\le7.5,\\
 r\ge1.015 & 7\le k\le7.5,\\
 k(r-1)\ge0.182 & k\le7.5 .
\end{array}
$$
In particular a nondisk at any first contact with the disk must have perimeter strictly below $2.08\pi$. The estimate does not resolve the comparison for all smaller perimeters.

We combine a family of lower bounds for real resolvents with upper bounds from the [translated Brownian hull](heat_extra.md) and the [angular cover](angles.md). The real resolvents are taken at several shifts of the same Dirichlet spectrum. At zero shift the inequality is a lower bound for torsional rigidity.

### 1. Trial functions constant on inner parallel curves

Write $k=\sqrt{\omega}>0$, $\delta=r^2-1$, and let $\lambda$ denote a Dirichlet eigenvalue sampled with probability equal to the squared integral of its real normalized eigenfunction divided by $\pi$. Put $y=\lambda/k^2$ and $[f]=\pi^{-1}\int_\Omega f$. For any polynomial $g$ with real coefficients and $g(1)=0$ we have, for $\sigma\ge0$,
$$
 \mathbb E\frac{1}{y+\sigma}
 \ \ge\
 \int_0^1 \left(2g(v)-\sigma g(v)^2-
         \frac{4}{k^2}(v+\delta)g'(v)^2\right)dv .              \tag{R1}
$$

Indeed let $d$ be distance to the boundary, $a(t)=|\{d>t\}|/\pi$, and $P(t)$ the perimeter of that set up to extinction. The coarea formula gives $a'=-P(t)/\pi$ almost everywhere since $|\nabla d|=1$ almost everywhere. The sets are convex and nested. If $b>t$ is before extinction then the inner set at $b$ plus a disk of radius $b-t$ lies in the inner set at $t$. By the width formula this gives $P(b)+2\pi(b-t)\le P(t)$. Thus
$$
 P(t)^2-4\pi^2a(t)\le P(0)^2-4\pi^2=4\pi^2\delta .
$$
For example one can differentiate the left side on compact subintervals before extinction. Perimeter is concave there by Minkowski interpolation and the width formula, so is locally absolutely continuous. Its derivative is at most $-2\pi$, and the expression is nonincreasing. At zero use convergence of the inner parallel bodies.

Under normalized area, $v=a(d)$ is uniform on $[0,1]$ by coarea and the monotone change of variable. In particular $g(a(d))$ is an admissible zero-trace test and
$$
 [|\nabla g(a(d))|^2]\le 4\int_0^1(v+\delta)g'(v)^2\,dv .
$$
The left side of (R1) is the supremum of $2[f]-\sigma[f^2]-[|\nabla f|^2]/k^2$ over real $H^1_0(\Omega)$, by completing squares in the spectral expansion. This proves (R1), including for nonsmooth convex domains.

For perspective, at $\sigma=0$ and $\delta>0$ the choice $g'(v)=-k^2v/(4(v+\delta))$, $g(1)=0$, is admissible by the same reasoning. It gives
$$
 \frac{Q_\Omega(0)}{\pi}\ge
 \frac18-\frac{\delta}4+\frac{\delta^2}4\log\frac{1+\delta}{\delta}.
$$
The certificate below uses only polynomial trials, so logarithm evaluations are unnecessary.

### 2. The scalar certificate

The [angular comparison](angles.md) proves strict comparison for $r\ge1.055$ at every frequency and for $r\ge1.030$ if $\omega\ge55$. For $\omega\le14$ use the [reciprocal-derivative comparison](inverse.md). Both transition points $\sqrt{14},\sqrt{55}$ lie inside the tested $k$ range. We check the following four closed bands, in each case assuming $r\le1.055$ and either $r\ge r_0$ or $k(r-1)\ge0.182$.
$$
\begin{array}{c|cccc}
 k&[3.7,5.5]&[5.5,6.3]&[6.3,7]&[7,7.5]\\ \hline
 r_0&1.040&1.030&1.020&1.015
\end{array}
$$
Together these comparisons imply all the claims.

The [integer rows](contact.json) and the [verification program](verify_contact.py) use the following conventions. Set $Q=10^9$, $A=2^{20}$ and $V=10^7$. Each row consists of an initial node index, a direction index $q$, a positive constant and a list of positive-weight terms. Divide the constant and all weights by $Q$. The direction is $\phi=2\arctan(q/A)$. The first test, with lower endpoint $y_0$ specified by the initial index, is
$$
 \frac{\cos\phi+y\sin\phi}{1+y^2}\le c+\sum w_j f_j(y)
 \qquad(y\ge y_0).                                             \tag{R2}
$$
Each term has type, integer parameter, integer weight and, for type 4, a trial vector. For types 0 through 3 the parameter divided by 100 is $p$. Use $L,J,G_0,G_1$ respectively at $p^2y$, as in (E1) of the heat note. For type 4 the parameter divided by 100 is $\sigma$. Use $f_j(y)=-1/(y+\sigma)$ and use the vector divided by $V$ as the coefficients $c_i$ of
$$
 g(v)=\sum_{i=1}^9 c_i(1-v^i)
$$
in (R1). Thus the upper bound for the expectation of type 4 is precisely the negative of the right side of (R1).

For the first test use the shared octave grid from $2^{-4}$ through $2^{20}$ with $N=256$ steps per octave. The array begins at index zero and has 6145 entries. The initial index may be any node except the last. For the function $D(y)$ equal to $y$ times the difference of the right and left sides of (R2), put $M=2+\sum w_j C_j$. For the four thermal kernels use $C_j=2,20,3,36$ respectively as proved in the heat note. For type 4 with zero shift take $C_j=0$. For positive shift use
$$
 y\frac{d^2}{dy^2}\left(\frac{-y}{y+\sigma}\right)
   =\frac{2\sigma y}{(y+\sigma)^3}\le\frac{8}{27\sigma}.
$$
Thus $D''\le M/b$ on an octave $[b,2b]$. Testing $D(y)/y\ge M/(8N^2)$ at the nodes from $y_0$ onwards suffices by the secant interpolation bound, including on the first partial octave. Above $2^{20}$ the projection is at most $2^{-20}$, each type 4 term before weighting is at least $-2^{-20}$, and the two possibly negative thermal kernels are bounded below by $-10^{-15}$ as in the heat note. The verifier checks the resulting inequality on $c$.

### 3. Averaging and the continuous angular cover

On a cell $k\in[l,h]$ use only rows with $y_0h^2\le5.78$, since Faber–Krahn gives $\lambda\ge5.78$ as in the reciprocal-derivative comparison. Let $z=pr/k$ and $z_+=1.055p/l$. For the four thermal kernels the upper bounds are
$$
 \begin{array}{c|l}
 0 & 1-2.25675z+1.387 z^2\\
 1 & -(p/k)^2/2+(T(2z_+)+U(z_+))/2\\
 2 & 1-1.128375 z+T(z_+)\\
 3 & 1-2.25675 z+T(2z_+)
 \end{array}
$$
by (E1), dropping the maximum with zero in the second line. Both tail functions are increasing.

For type 4 write $L=\int g$, $M=\int g^2$, $D=\int v(g')^2$ and $E=\int(g')^2$ over $0\le v\le1$. Its upper bound is
$$
 \sigma M-2L+\frac{4}{k^2}(D-E+r^2 E).
$$
For instance the entries of the three quadratic forms $M,D,E$ for indices $i,j$ are
$$
 1-\frac1{i+1}-\frac1{j+1}+\frac1{i+j+1},\qquad
 \frac{ij}{i+j},\qquad\frac{ij}{i+j-1}.
$$
All coefficients are computed as fractions. Dropping the frozen positive tails for a moment, the combined expression has the form
$$
 C+B r/k+(D_0+D_1 r^2)/k^2,\qquad B\le0,\quad D_1\ge0.
$$
Thus it suffices to test the two endpoints in $r$ by convexity. On $k\in[l,h]$ the interval used is $[\min\{r_0,1+0.182/h\},1.055]$. It contains all perimeter ratios required anywhere in the cell. For fixed $r$ it is convex in $1/k$ if $D_0+D_1 r^2\ge0$ and decreasing in $1/k$ otherwise. Either way the maximum is attained at an endpoint. The verifier uses the four corners and adds the upper bounds for the tails. The resulting total $U_i$ bounds the projection of $F_\Omega=i\omega Q_\Omega/\pi$ onto direction $\phi_i$.

As in the angular comparison, let $B_*$ be the disk modulus lower bound at $l$, using the positive series through index 64. It applies to the full cell by monotonicity. If $b=\tan(\arg F_\Omega/2)$, the row proves the claim wherever
$$
             2B_*(b-q/A)^2<B_*-U_i .
$$
Indeed $0\le b\le1$ and the angle difference has cosine at least $1-2(b-q/A)^2$. Use $S=10^{15}$, $H=2^{28}$. Bounds on the two sides are rounded outwards with $d=Q S B_*$ and $u_i=Q S U_i$ integers. If $u_i<d$, the interval for $Hb$ has center $Hq/A$ and integer radius
$$
 \left\lfloor\sqrt{\left\lfloor ((d-u_i)H^2-1)/(2d)\right\rfloor}\right\rfloor .
$$
The subtraction ensures strictness at both endpoints. The verifier checks that these closed intervals cover the full real interval $[0,H]$. If needed the frequency cell is split into closed children with a common endpoint. The cell endpoints are integer multiples of $10^{-6}$.

### 4. Reproduction and scope

Run from this directory with Python 3.10 or newer and assertions enabled.

    python -I -B verify_contact.py

This uses the existing integer routines in [verify_heat_extra.py](verify_heat_extra.py), [verify_angles.py](verify_angles.py) and their dependency [verify_stronger.py](verify_stronger.py). The heat kernels are rounded down for (R2), and the rational type 4 kernel uses floor division including for negative values. For the expectation bounds the coefficients $C,B,D_0,D_1$ are rounded upwards before substitution of the positive arguments. This preserves $B\le0$ and $D_1\ge0$. The [run log](verify_contact-output.txt) reports 128 directions and 1051 accepted cells. The optional search (ancillary file `search_contact.py` omitted) uses numerical optimization to find candidate inequalities. No optimization accuracy is assumed in the proof.

The estimates concern all convex domains in the stated range. No regularity, symmetry, spectral truncation or condition on the number of angular modes is imposed. The proof does not assume the existence of a first contact.

---

<a id="part-13"></a>

## 13. A comparison through frequency 17 for arbitrary convex sections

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

### 1. Normalization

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

### 2. Signed correction to the cubic interactions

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

### 3. Quartic bounds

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

### 4. Three directions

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

### 5. Uniform scalar checks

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

### 6. Triangular certificate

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

---

<a id="part-14"></a>

## 14. A radial correction and the comparison through frequency 22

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

### 1. More signed interactions of the reciprocal derivative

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


### 2. A radial part of the trial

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

### 3. Trials, phase and mass intervals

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

### 4. Bounds outside the finite tables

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

### 5. Enclosures in frequency and mass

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

### 6. Summing all interactions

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

---

<a id="part-15"></a>

## 15. A frequency-dependent perimeter constraint and a four-direction estimate

Zongzheng Zhang, Tsinghua University  
Supplement for [PC-90962](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605)

**Theorem.** For any bounded convex open planar section $\Omega$ of
area $\pi$, let $Q_\Omega$ denote the integral of the solution of
$(-\Delta+iw)u=1$ with zero Dirichlet data, and $B$ the unit disk.
If $\Omega$ is not a disk then
$$
                  |Q_\Omega|<|Q_B| \qquad (0\le w\le26).
$$
The comparison through 22 is [proved separately](mixed2.md).
Here we keep the same notation, including $q_U=Q_U/\pi$,
$\delta=|q_B|$ and $D_\theta=\operatorname{Re}(e^{i\theta}(q_B-q_\Omega))$.
The argument addresses all mixtures of low and high modes,
including resonant modes of unrelated phases. It leaves the full
frequency comparison open.

### 1. The first nonlinear interaction

Use the centered Riemann map of the preceding comparison.
In particular $p_n=n|a_n|^2$, $\mu=\sum_{n\ge3}p_n=1-a^2$.
At equality of the moduli the [perimeter estimate](contact.md)
gives $r=P/(2\pi)<1.04$, hence $0<\mu<0.162$.
In fact if $22\le u\le w\le26$ the same result gives
$$
    r<r_*=1+\eta,\qquad \eta=0.182/\sqrt u .
$$
So the estimate (B9) improves to
$$
   p_3/\mu\ge f_u(\mu)=4-4r_*(r_*-\sqrt{1-\mu})/\mu .          \tag{B18}
$$
The derivation in (B9) works verbatim because
$(1+a^2)/(2a)<1.004<r_*$ for $0.91543<a\le1$.
In particular $f_u$ is increasing. This constraint will be used
at every mass scale where the low-degree interactions approach
the limit of the test.

In §1 of the preceding comparison the error after keeping the signed
cubic terms involves the coefficients $y_j$ of $T=gS$. The leading
coefficient is $y_5=x_3^2$, depending only on the first nonconstant
coefficient of the derivative. Give it its own Young parameter
$$
        e_5=0.215,\qquad e_j=e=0.31\quad(j\ge6).
$$
Keep $J=16$. In (B10) change precisely the following terms.
$$
 \begin{aligned}
 E_n&={\bf1}_{n\le J}\,2n I_n^2
          \sum_{j=5}^{n-2}\frac{n+1-j}{e_j I_j},\\
 D_{33}&=18\big((1+e_5)I_5-(1+e)I_7\big).
 \end{aligned}                                                    \tag{B19}
$$
Indeed the $j$-th square in the proof now carries $1/(e_j I_j)$
and charges $e_j I_j|y_j|^2$. The change left over in the Hardy
estimate is exactly $(e_5-e)I_5|x_3|^4$ before the factor of two.
This gives (B19) since $|x_3|^2=3p_3/(1-\mu)$.
No other entries change. In particular one must also charge the
larger $E_n$ cost for every $7\le n\le16$.

Use (B11)–(B13) with these changes, $\tau_3=13/10$ in (B5) and
$\tau_n=1$ otherwise. The common trial is still
$\psi=d(t)\operatorname{Re} S+\mu c(t)$. In increasing degree use
$$
 \begin{aligned}
 10^4d&=(-270,-929,4000,-4681,2395,-515),\\
 10^4c&=(65,640,-3410,4860,-2885,730).
 \end{aligned}
$$
Both coefficient sums are zero.

### 2. Angular implications at equality of moduli

On each block $[u,v_0]$ of length $1/8$ put
$\theta_*=-\arg q_B((u+v_0)/2)$,
$\epsilon=(v_0-u)/(2u)<0.003$, and $\theta_U=-\arg q_U$ at the
current frequency. With $\theta=\theta_*+\alpha$ and
$s=\beta\delta(v_0)/0.162$, our four tests are
$$
 D_\theta+s\mu\ge10^{-6}\mu .
$$
The last three columns are parameters for the estimates below.
$$
 \begin{array}{r|rrrr}
 \alpha&\beta&K&\kappa&\sigma\\ \hline
 -0.400&0.044&0.930&0.866&3.00\\
 -0.150&0.0054&0.870&0.760&3.00\\
 -0.026&0&0.840&0.710&3.28\\
  0.080&0&0.840&0.710&3.55
 \end{array}
$$
As in §4 of [the three-direction comparison](mixedband.md),
at equality of moduli
$$
 |\theta_B-\theta_*|\le\epsilon,\qquad
 \arcsin(u\delta(u))\le\theta_\Omega\le\arctan(v_0/5.78).
$$
In particular the verifier establishes
$0<\theta_*-0.4<\arcsin(u\delta(u))$ and
$\arctan(v_0/5.78)+\epsilon<\theta_*+0.16$.

Suppose $0<\theta<\theta_\Omega\le\theta_B-\gamma$ with
$\alpha<0$. Comparison of cosines gives
$$
 D_\theta\le-2\delta(w)\sin(\gamma/2)
                         \sin(-\alpha-\gamma/2-\epsilon)
$$
for the parameters below. This contradicts
$D_\theta>-\beta\delta(w)$ if the product with factor two is
above $\beta$. The verifier checks this first with
$(\alpha,\gamma)=(-0.4,0.14)$, then with $(-0.15,0.045)$.
Indeed after the first step
$\theta_\Omega>\theta_B-0.14>\theta_*-0.15$, so the second
step is applicable. It follows that the midpoint of
$\theta_B,\theta_\Omega$ lies between the last two trial directions,
since $0.045/2+\epsilon<0.026$. Both projections are positive by
the two tests with $\beta=0$. Their positive linear combinations
give a positive projection at the midpoint, which is impossible at
equality of moduli. Continuity from 22 suffices to finish the argument
once the tests are established.

### 3. The diagonal and the infinite sums

For each mass interval with left endpoint $z$, put
$\lambda=0$ when $z<0.095$. Otherwise take a nonnegative downward
rounding of $0.08\max(0,z-\sigma\eta)$ at scale $10^9$.
Use the diagonal
$$
      \widetilde h_n=h_n+s+\lambda(f_u(z)-{\bf1}_{n=3}),
$$
omitting the last term whenever $\lambda=0$. As in §3 of the
preceding comparison, the last term contributes a nonpositive
total by (B18). The verifier uses all of the following endpoints,
divided by 1000.
$$
 \begin{gathered}
 0,25,50,70,85,95,100,104,108,112,115,118,\\
 120,122,124,125,126,\ldots,148,\ 150,152,\ldots,162 .
 \end{gathered}
$$

Take $M=42$, $N=192$. The verifier checks (B14) using the values of
$K$ above, so that $4ijL|Z_{ijL}|\le K^2+3\cdot 2^{-L}<\kappa$
for the two nonconstant weights, $i,j\ge3$, $L\ge M+4$.
In (B15) use the modified bounds
$$
 \begin{aligned}
 q_{3n}&\le\kappa(5/52+3/(26(M+4))),\\
 q_{mn}&\le\kappa(1/8+3/(20(M+4)))\quad(4\le m\le n),
 \end{aligned}
$$
for $n>M$. These follow by inserting $13/10$ in the derivation of
(B6). Keep $|G_{mn}|\le\kappa/2$.

On $[0,1]$ we have $\max(|d|,|c|)<0.05$,
$|d'|\le0.006+0.17(1-t)$ and $|c'|<0.065$, verified in the
degree-32 Bernstein basis. For $n>N$ retain (B16) unchanged.
Indeed the bound for $2n\int t^{n-1}|(d+\mu c)V|$ now has numerator
$0.012+0.34/(n+2)+2\mu\cdot0.065$ over $n+1$. Thus the total
cost before the gradient term is less than $0.8/(n+1)$ by the
same estimates there. For the gradient cost use
$$
 \frac{2(2+e+1/e)}{0.838}
 \left(0.006^2+\frac{2\cdot0.006\cdot0.17}{n+2}
                 +\frac{2\cdot0.17^2}{(n+2)(n+3)}\right)<0.0015.
$$

### 4. Uniform verification

The [verifier](verify_mixed3.py) implements exactly the
mass interpolation and signed numerator arithmetic of §5 of
[the preceding comparison](mixed2.md). The product terms have
degree two in $\mu$, and the polynomial part of the diagonal has
degree three. Frequency interpolation uses the five equally spaced
nodes of a closed block, with the direction and the additive shift
held fixed. The following bounds justify the same $10^{-6}$
allowance in this larger range.

On a disk of radius seven around a frequency in $[22,26]$,
$15\le|\xi|\le33$. Thus the radial resolvent estimate used there
gives $\|v_\pm\|_\infty\le1+33/\sqrt2<25$ on the complex disks.
The trial bounds in §3 give analytically continued weights bounded in modulus
by $25+33(1+0.162)\cdot0.05<27$. Consequently the same common
bound 1000 holds on every interpolated scalar, including mixed
Bernstein products. Indeed $|L_n|\le 2(1+25^2)/15$, the kernel
costs are bounded as before using 31, and $|q_{mn}^{\rm pol}|$
is at most $(13/10)^2 31^2/4$. The additional integrals in
(B11) use $|V|\le25$ and the trial bounds in §3.

The normalized Bessel series used at real nodes have terms
$(s/4)^i j!/(i!(i+j)!)$ with $s=iw$ and $j=0,2$.
For the disk response and denominator use degrees through 32.
For the radial numerator use degrees through 16 in $t$.
The respective errors are bounded by
$$
     2\cdot7^{33}/(33!)^2<10^{-40},\qquad
     2\cdot7^{17}/(17!)^2<10^{-10}
$$
by the ratio test, since $w/4\le7$. The denominator modulus exceeds
one at the nodes as verified. With $|v|\le1$ at real nodes and the
trial bounds of §3, all weights have absolute value below three.
Thus the same product estimates as in the preceding comparison
justify $10^{-8}$ for the node error, and the total after
interpolation is bounded by
$1000\cdot56^{-5}\cdot4!/4^5+20\cdot10^{-8}<10^{-6}$.

Finally use (B17) unchanged with the present $\widetilde h_n$.
All constants in the infinite-output estimate of §6 there are
unchanged, since $N=192$, $N/2+1>M$, and the bound on the cubic
numerators for $n>M$ is still $\kappa/2$. The program checks the
positive gaps for each output up to $N$, the common gap beyond
$N$, and the infinite-output reserve $0.0015$. The resulting
four lower bounds prove the assertion of §2.

For reproduction with assertions enabled and python-flint 0.9.0 use

~~~sh
python -I -B verify_mixed3.py
~~~

See the [recorded run](verify_mixed3-output.txt).

---

<a id="part-16"></a>

## 16. A perimeter comparison at inverse frequency scale

Zongzheng Zhang, Tsinghua University  
Further estimates for [PC-90962](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605)

**Theorem.** Let $\Omega$ be a bounded open convex planar section of area $\pi$, let $B$ be the unit disk and let $Q_\Omega$ be the integral of the zero-trace solution of $(-\Delta+i\omega)u=1$. Put
$$
 k=\sqrt{\omega},\qquad r=P(\Omega)/(2\pi)=1+d .
$$
Either condition
$$
                  kd\ge0.225\qquad\text{or}\qquad k^2d\ge38          \tag{IB1}
$$
implies $|Q_\Omega|<|Q_B|$. In particular, a potential counterexample of small perimeter deficit $d>0$ must have $\omega<38/d$. The theorem allows arbitrary convex sections, including polygons with any number of sides. It leaves smaller positive deficits unresolved.

Sections 1–5 prove the new high-frequency estimate. The important point is that the angular spread of nearest normals can be controlled **on average over the distance measure**. A pointwise bound alone loses a power of the deficit. Section 6 gives a separate certificate for the middle frequencies.

### 1. A disk bound and a distance identity

Write $z=k e^{i\pi/4}$, $s=z^2=i k^2$, $F=sQ_\Omega/\pi$ and denote the corresponding disk quantity by $F_B$. We use
$$
             |F_B|\ge1-\sqrt2/k+(1-0.45/k)/k^2,\qquad k\ge7.5.    \tag{IB2}
$$
Indeed, with $D=z I_1(z)/I_0(z)$ and $W=D-z+1/2$, the equations in [Section 11](global.md) give
$$
 kW'=-(2z-1+W)W-1/4,\qquad F_B=(1-1/z)^2-2W/z^2.
$$
At $k=7.5$ the [rational verifier](verify_innerband.py) checks $|W|<0.225/k$. It sums $I_0$ and $zI_1$ through $j=25$ using terms $(ik^2/4)^j/(j!)^2$ and $2j$ times those terms. The error for either sum is at most $104$ times the modulus of the first omitted $I_0$ term, by the successive ratios. On $|W|=0.225/k$ the radial derivative is strictly below the barrier derivative because $0.225(\sqrt2-2/k-0.225/k^2)>1/4$. This proves (IB2).

Let $h$ be distance to the wall, $\mu=-\Delta h$ in $\Omega$, $e=e^{-zh}$, and $R_s=(-\Delta_D+s)^{-1}$ for the Dirichlet Laplacian. By [Section 7](proof.md) and the exponential integral bound of [Section 11](global.md),
$$
 F=1-2r/z+\frac1{\pi z}\int ve\,d\mu,\qquad
 |F-(1-2r/z)|\le 2\sqrt2(r/k)^2,\qquad v=1-su .
$$
The latter estimate only uses the survival-function comparison there, which holds for every $k>0$. Since $(-\Delta+s)e=-ze\mu$ and $v-e$ has trace zero, $v=e+zR_s(e\mu)$. Hence
$$
 F=1-2r/z+\frac1{\pi z}\int e^2\,d\mu
                   +\frac1\pi\langle e\mu,R_s(e\mu)\rangle .         \tag{IB3}
$$
The pairing is bilinear. We first prove the high-frequency bound for polygons, where $\mu$ is a finite sum of bounded densities on segments and the line trace estimate after zero extension puts these loads in $H^{-1}$. The limit argument is in Section 5.

Throughout Sections 2–5 take $k\ge165$ and $0\le d\le0.0064$. By the spectral representation $\phi=\arg F\ge0$. The preceding bound on $F$ gives $\phi\le0.02$. All comparisons below project onto this direction.

### 2. Inner perimeters and local mass

Let $p(l)$ be the perimeter of $\{h>l\}$ divided by $2\pi$, and $a(l)$ its area divided by $\pi$. Up to extinction at $\rho$, the perimeter is concave, $q=-p'\ge1$ almost everywhere, and
$$
 a(l)=2\int_l^\rho p(b)\,db,\qquad p(l)^2-a(l)\le\delta=r^2-1
$$
by [the inner-parallel argument](contact.md). At differentiability points, integrating the tangent upper bound $p(l)-q(l)(b-l)$ gives $a(l)\le p(l)^2/q(l)$. In particular, for $l\le h_0=1/16<1/(2r)\le\rho$,
$$
       1\le q(l)\le1+\epsilon,\qquad \epsilon=\frac{\delta}{1-r/8}.    \tag{IB4}
$$
Under $h$, the image of $\mu$ is $-2\pi\,dp$ with total mass $2\pi r$. Replacing this image by $2\pi\,dl$ on the full positive half-line in the first integral correction in (IB3) gives $1/z^2$, of nonpositive projection. The error, multiplied by $k^2$, is bounded by
$$
             \sqrt2\,\epsilon+(2rk+\sqrt2)e^{-\sqrt2 k h_0}.         \tag{IB5}
$$

For a polygon, view $h$ on the whole plane as the minimum of the signed distances to its edge lines. This gives a concave extension. The measure $-\Delta h$ on the plane dominates the interior measure. Across an interface of two closest edges with normals separated by angle $\alpha$, its line density is the gradient jump $2\sin(\alpha/2)$. This follows by integration by parts in the finitely many regions of affinity. Vertices carry no atoms.

At almost every fixed $0<l<h_0$, write $x_i$ for vertices of the inner polygon and $I_i$ for their exterior normal arcs of lengths $\alpha_i$. These arcs partition the circle up to endpoints. Along the interface the speed of $x_i$ with respect to $l$ is $1/\cos(\alpha_i/2)$, by the two moving line equations. Thus on this layer the disintegration of $\mu/(2\pi)$ with respect to $dl$ is
$$
           M_l=\frac1{2\pi}\sum_i 2\tan(\alpha_i/2)\,\delta_{x_i}.
$$
Opposite active normals would force extinction, and changes of the active edge list only give finitely many exceptional levels. In view of (IB4), changing the weights from $\alpha_i$ to $2\tan(\alpha_i/2)$ contributes nonnegative extra mass at most $\epsilon$ after normalization.

Center the polygon so that the support function $H=r+\eta$ has vanishing first harmonics. Then $\eta$ has mean zero and
$$
 \frac1{2\pi}\int(\eta'^2-\eta^2)=\delta,\qquad
 \frac1{2\pi}\int\eta'^2\le4\delta/3,\qquad
 \|\eta\|_\infty\le\xi=\sqrt{3\delta/2}.
$$
Indeed $H''+H$ is the sum of edge lengths at the corresponding normals, by the jumps of the support derivative. Its mass is $2\pi r$ and its pairing with $H$ is twice the area, by the divergence theorem. The bounds follow from Parseval and Cauchy–Schwarz with $\sum_{|n|\ge2}(n^2-1)^{-1}=3/2$.

For $x=x_i$ and $0\le b\le b_0=1/25$, consider all active outer normals of the extended distance at points of the closed ball $\overline B(x,b)$. Each such $n$ satisfies
$$
 H(n)-x\cdot n\le l+b|n-n_x|\le l+2b
$$
for any fixed active normal $n_x$ at $x$, by comparing the two affine functions at the active point. Therefore $x\cdot n\ge m=1-\xi-h_0-2b_0>0$. The normals span an arc $J_i(b)$ of length $\Phi_i(b)<\pi$ containing $I_i$. If $n_\pm$ are the two extreme normals and $n_0$ the midpoint normal, then $x\cdot n_0\ge m$. Averaging the two displayed bounds at $n_\pm$ and using $H(n_0)-x\cdot n_0\ge l$ gives, with $\Phi=\Phi_i(b)$,
$$
    m(1-\cos(\Phi/2))\le b\Phi/2+\tfrac12\int_{J_i(b)}|\eta'| .      \tag{IB6}
$$
Here $|n_+-n_x|+|n_--n_x|\le\Phi$.

By the divergence theorem on the ball for the extended distance, at almost every radius
$$
               \mu(B(x_i,b))\le b(\Phi_i(b)+2\sin(\Phi_i(b)/2))
                              \le 2b\Phi_i(b).                     \tag{IB7}
$$
The flux of $-\nabla h$ is at most the integral of the support of the normal arc against circular directions, giving the first bound. For arbitrary radii the estimate $2\pi b$ follows from the unit gradient.

### 3. Averaging the angular spread

Use the following constants, with $d_*$ an upper bound on $d$.
$$
\begin{array}{c|ccc}
 d_* & P_* & C & D_*\\ \hline
 0.00155&1.1&5.21&38\\
 0.00640&1.8&6.00&50
\end{array}
$$
The verifier checks at the upper endpoint that
$$
 m(P_*/8-P_*^3/384)>b_0/2+\sqrt{2\pi\delta/(3P_*)},
 \qquad 2m(1/8-P_*^2/384)C>1 .
$$
By Cauchy–Schwarz in (IB6) and $1-\cos(\Phi/2)\ge\Phi^2/8-\Phi^4/384$, one has $\Phi<P_*$. Indeed $\Phi/8-\Phi^3/384$ is increasing through $\pi$. Returning to (IB6) now yields
$$
            \Phi_i(b)\le C\left(b+\frac1{|J_i(b)|}
                                   \int_{J_i(b)}|\eta'|\right).
$$
For fixed $l,b$, put $Z=(\Phi_i(b)/C-b)_+$ on $I_i$. The normalized length of $\{Z>u\}$ is at most
$$
                   \min\{1,\,8\delta/(3u^2)\}.
$$
To see this, retain only the $J_i$ from arcs with $Z>u$. Each has average of $\eta'^2$ above $u^2$. A minimal subfamily with the same union has multiplicity at most two. Indeed, among three arcs containing a common point, the two extending farthest on either side of that point cover the third, or one covers both others. Thus the length of the union is at most $2\int\eta'^2/u^2$. Integration of the distribution bound and the extra-mass estimate after (IB4) give
$$
       \int\Phi_i(b)\,dM_l(x_i)
         \le C(b+\sqrt{32\delta/3})+\pi\epsilon .                  \tag{IB8}
$$
This replaces the largest angular spread by a bound of order $b+\sqrt d$.

### 4. The quadratic correction

Put $t=kh/\sqrt2$, $\beta=\pi/8+\phi/2$, $g(t)=e^{-t}\cos(t+\beta)$. We claim
$$
 \operatorname{Re}\left(e^{-i\phi}\langle e\mu,R_s(e\mu)\rangle\right)
             \le \sqrt2\int g(t)^2 R_{k^2}\mu\,d\mu .               \tag{IB9}
$$
For each real eigenfunction let $X+iY$ be its coefficient against $e^{-i\phi/2}e\mu$. Then
$$
 \frac{\lambda(X^2-Y^2)+2k^2XY}{\lambda^2+k^4}
 \le \frac{\sqrt2}{\lambda+k^2}
       (X\cos(\pi/8)+Y\sin(\pi/8))^2 .
$$
The difference is a quadratic form of determinant zero and positive trace. Summing is justified by the $H^{-1}$ norms, and the coefficient on the right before squaring is that of $g\mu$. Finally
$\langle g\mu,R_{k^2}(g\mu)\rangle\le\int g^2 R_{k^2}\mu\,d\mu$
by symmetry and positivity of the real kernel. Equivalently, for simple $g$ apply $2ab\le a^2+b^2$ to the nonnegative symmetric matrix obtained by pairing loads restricted to parts of a partition, then pass to uniform limits using the line trace bound.

We detail an upper kernel estimate for $R_{k^2}\mu$ that retains a boundary reflection. Write
$$
 K(u)=\int_0^\infty e^{-u\cosh v}\,dv,\qquad
 H_t(u)=K(u)-K(u+2\sqrt2 t).
$$
The free kernel of $-\Delta+k^2$ is $K(k|x-y|)/(2\pi)$ by integrating the Gaussian heat kernel against $e^{-k^2\tau}d\tau$ and substituting $\tau=|x-y|e^v/(2k)$. For each edge half-plane, odd reflection of the load gives the difference of two such kernels. The half-plane solution dominates the domain solution by the weak maximum principle, and the ordering holds also on the segment traces. More explicitly, the odd load is in $H^{-1}(\mathbb R^2)$ by the line trace estimate. The free convolution is its $H^1$ solution by Fourier transformation. Its values against line loads are continuous, since the logarithmic singularity is uniformly integrable along a finite segment. The growth $K(u)=O(1+|\log u|)$ near zero follows by splitting at $\log(2/u)$ in its integral. Positivity on the half-plane follows by reflection and monotonicity. There are only finitely many half-planes.

At a point $x$ choose a closest edge. The reflected distance is at most $|x-y|+2h(x)$. Thus the half-plane kernel is bounded by $H_t(k|x-y|)/(2\pi)$. The function $H_t$ is nonnegative and decreasing by the integral representation, so the bound integrates by layers as
$$
 R_{k^2}\mu(x)\le\frac1{2\pi}\int_0^\infty[-H_t'(u)]
                                      \mu(B(x,u/k))\,du .
$$
In particular $R_{k^2}\mu\le\pi/(2k)$ by the global ball bound and $\int_0^\infty K=\pi/2$. Also $\int_0^\infty uK(u)\,du=1$. Both identities follow by integrating first in $u$. For $l<h_0$ set
$$
 J=C\sqrt{32\delta/3}+\pi\epsilon,\qquad
 A(t)=\frac2\pi\int_0^\infty H_t(u)\,du,\qquad
 T(b)=(b+1)\sqrt{\frac{\pi}{2b}}e^{-b}.
$$
By (IB7)–(IB8), and using the global bound at $u>k/25$,
$$
 \int R_{k^2}\mu\,dM_l
       \le \frac{J}{2k}A(t)+\frac{2C}{\pi k^2}
                   +\frac{1+\epsilon}{k}T(k/25).                  \tag{IB10}
$$
Indeed $\int u^2(-H_t')\le 2$ and
$\int_b^\infty u(-H_t')\le bK(b)+\int_b^\infty K\le T(b)$
since $\cosh v\ge1+v^2/2$.

The needed integrals are
$$
        \int_0^\infty g^2\,dt\le1/4,\qquad
        \int_0^\infty g^2 A(t)\,dt\le0.61/4 .                    \tag{IB11}
$$
The first integral equals $1/4+(\cos(2\beta)-\sin(2\beta))/8$. For the second, subtract from the first
$$
 \frac2\pi\int_0^\infty\frac1{\cosh v}
           \int_0^\infty e^{-(2+2\sqrt2\cosh v)t}\cos^2(t+\beta)\,dt\,dv.
$$
For $j=1,\ldots,40$ on $[(j-1)/10,j/10]$ replace $\cosh v$ by an upper bound $c$ on $\cosh(j/10)$, and $\sqrt2$ by an upper bound $U$. The integrand decreases in those parameters. The inner integral after substitution is bounded below, with $a=2+2Uc$, by
$$
           \frac1{2a}+\frac{0.692a-1.448}{2(a^2+4)}
$$
using $\cos(2\beta)>0.692$ and $\sin(2\beta)<0.724$. The verifier sums these lower rectangles using rational bounds for both exponentials in the hyperbolic cosine.

Combining (IB9)–(IB11), $dl=\sqrt2\,dt/k$, and $\mu\{h\ge h_0\}\le2\pi r$, the projected quadratic term of (IB3), multiplied by $k^2$, is bounded above by
$$
      0.305 J+\frac{2C}{\pi k}+(1+\epsilon)T(k/25)
                          +\sqrt2\pi r k e^{-\sqrt2 k/16}.         \tag{IB12}
$$

### 5. Using the high-frequency estimate

We have $|1-2r/z|\le1-\sqrt2 r/k+r^2/[k^2(1-\sqrt2 r/k)]$. With (IB2), (IB5) and (IB12) this gives
$$
 k^2(|F|-|F_B|)\le-\sqrt2 k d+a_2\sqrt d+a_1d+a_0/k ,
$$
where admissible coefficients are
$$
\begin{aligned}
 a_2&=0.305 C\sqrt{32(2+d)/3},\\
 a_1&=\frac{2+d}{1-\sqrt2 r/k}
           +(\sqrt2+0.305\pi)\frac{2+d}{1-r/8},\\
 a_0&=\frac{\sqrt2 r}{1-\sqrt2 r/k}+0.45+\frac{2C}{\pi}
       +[(2+\sqrt2\pi)rk+\sqrt2]k e^{-\sqrt2 k/16}
       +(1+\epsilon)k T(k/25).
\end{aligned}
$$
For each row of Section 3, bound all coefficients at $d=d_*$ and $k=165$. This uses monotonicity, including that the two exponential terms in $a_0$ decrease there and beyond. The verifier checks
$$
            \sqrt2>\frac{a_2}{\sqrt{D_*}}+\frac{a_1}{165}
                                      +\frac{a_0}{D_*}.
$$
Thus the comparison is strict if $k^2d\ge D_*$ in that row.

For an arbitrary convex section approximate its closure in Hausdorff distance by convex polygons normalized to area $\pi$. Their perimeters converge by the width formula. At fixed $k$ the solutions extended by zero are bounded in $H^1_0$ on a common box by the real part of the weak equation and Poincaré. Every weak limit vanishes almost everywhere off the section and belongs to its zero-trace space by Lipschitz regularity. Interior test functions eventually lie in every polygon, so the limit solves the required equation. Uniqueness gives convergence of the integrals. The upper estimate above passes to the limit with its numerical strict margin. At an endpoint $d=d_*$ one may first increase $d_*$ slightly in the estimates, as the tests for $P_*,C$ and the final margin are strict, then decrease it to the stated endpoint. The same applies to the ceiling $0.0064$ used to bound $\phi$.

### 6. The interval $7.5\le k\le200$

By [the perimeter comparison](contact.md), only $r\le1.030$ needs attention here. We show strict comparison when $r\ge1+0.225/k$. Use the same spectral probability measure as [the heat note](heat_extra.md), so that
$$
   y=\lambda/k^2,\qquad F=\mathbb E\frac{1+iy}{1+y^2}.
$$
Write $q=1/k$ and $t=r/k$ in this section. From Section 1 we can write $\operatorname{Im} F=\sqrt2\,t+v t^2$ with $-2.829\le v\le2.829$. Instead of covering all possible arguments of $F$, it suffices to cover this interval of $v$.

**Scalar rows.** In [innerband.json](innerband.json) a band is $[a,b,\text{rows}]$, with $a,b$ the endpoints in thousandths of $k$. Each row gives two endpoints in thousandths of $v$, then $\alpha,c$ and terms $[j,p,w]$. Divide $\alpha,c,w$ by $10^{11}$ and $p$ by $100$. For $j=0,1,2,3$ use, respectively,
$$
       f_j(u)=e^{-u}\{1,\ u/2-u^2,\ 1+u,\ 1+u-2u^2\}_j .
$$
The verifier proves for each row
$$
           \frac{1+\alpha y}{1+y^2}\le c+\sum w f_j(p^2 y)          \tag{IB13}
$$
from $y_0=5.78/(b/1000)^2$ rounded down to a multiple of $2^{-34}$, through infinity. This suffices by the Faber–Krahn bound in [the reciprocal-derivative note](inverse.md).

For completeness, on a cell $[m,2m]$ bound the absolute second derivative of the left side by $3/\max(1,m^3)$ using $(1-i\alpha)/(1-iy)$ and $\alpha\le1/2$. For each polynomial $P$ multiplying the exponential on the right use $p^4 e^{-u}|P-2P'+P''|$ with the absolute values of the three coefficients, upper endpoint $2p^2m$ for powers and lower endpoint $p^2m$ for the exponential. If $p^2m\ge64$ use $64$ for both, since $u^j e^{-u}$ decreases for $j\le2$ there. Sum the bounds with the weights to give $M$. On dyadic subdivisions of this cell the nodal gap must be at least $M$ times the squared subinterval length divided by eight, by the secant interpolation error. Integer bisection is on the mesh $2^{-34}$ and the final cell ends at $2^{20}$. Above that point the left side is at most $2^{-20}$ and the possibly negative kernels are at least $-10^{-15}$ using $2\cdot 64^2\cdot10^{15}<2^{64}<e^{64}$. The constant is checked to cover these tails.

**Expectations.** For a closed frequency cell with left endpoint $l$ in ordinary units, let $z=pt$ and $z_+=1.030p/l$. Use (E1) of the heat note to bound the expectations for the four types by
$$
\begin{aligned}
  &1-2.25675z+1.387z^2,\\
  &-(pq)^2/2+(T(2z_+)+U(z_+))/2,\\
  &1-1.128375z+T(z_+),\\
  &1-2.25675z+T(2z_+),
\end{aligned}
$$
where here $T(z)=1.129z(1+z^2)e^{-1/z^2}/(2+z^2)$ and $U(z)=0.847z^3 e^{-1/z^2}$. These are increasing. Thus (IB13) gives
$$
         \operatorname{Re}F+\alpha\operatorname{Im}F
                    \le C+B t+E q^2+G t^2+\text{tails}=:L,
$$
where $B,E\le0$, $G\ge0$ and the nonnegative tails are frozen at the indicated endpoint. The symbols $C,B$ now refer to scalar coefficients.

**Continuous parameters.** Put $I=\sqrt2 t+v t^2$. Since $\operatorname{Re}F\ge0$, we have $|F|^2\le(L-\alpha I)^2+I^2$. At fixed $t,q$ this bound is convex in $v$, so test its two endpoints. It decreases in $t$ on each entire band. Indeed, with $t_*=1.030\cdot1000/a$, $q_*=1000/a$, $V=2.829$ and $J_*=\sqrt2 t_*+Vt_*^2$, the verifier checks
$$
 \begin{aligned}
  &\sqrt2>2Vt_*,\quad g=C+B t_*+E q_*^2-\alpha J_*>0,\quad -B-2Gt_*>0,\\
  & g(-B-2Gt_*)>J_*(\sqrt2+2Vt_*).
 \end{aligned}
$$
These bound $L-\alpha I$ from below by $g$, its derivative from above by $B+2Gt_*$, and $I,I'$ by $J_*,\sqrt2+2Vt_*$.

Substitute $t=q+0.225q^2$. The squared lower bound in (IB2) minus the two squares is a polynomial in $q$ of degree at most eight. The verifier bounds its coefficients using rational replacements for $\sqrt2$ before squaring, rounding up in the disk subtraction and in $I$, down in the $-\alpha I$ term. All squared quantities before squaring are positive with these replacements. It evaluates a lower bound termwise by sign on each reciprocal-frequency cell and bisects the original frequency cell as needed, with the tails recomputed for each child. The accepted closed cells cover the full range without gaps.

### 7. Combining the estimates and reproduction

For $k\le7.5$, either condition of (IB1) implies $kd\ge0.182$ and [the previous comparison](contact.md) applies. On $[7.5,200]$ use Section 6 when $kd\ge0.225$. If instead $k^2d\ge38$ and $kd<0.225$, then $k>165$ and $d<0.00155$, covered by Section 5. For $k\ge200$ we can assume $kd<1.25$ by [the exit estimate](tail.md). Thus $d<0.0064$ and (IB1) implies $k^2d\ge38$. Use the first row of Section 3 for $d\le0.00155$ and the second otherwise, since $0.00155\cdot200^2>50$.

Run the [verifier](verify_innerband.py) with assertions enabled, Python 3.10 or newer, from this directory.

    python -I -B verify_innerband.py

The [run record](verify_innerband-output.txt) covers all geometry checks and 16 frequency bands. The sole imported local routines are the integer exponential and rounding routines and scale from [verify_stronger.py](verify_stronger.py). All scalar gaps are rounded down and all tails up. The optional numerical search (ancillary file `search_innerband.py` omitted) uses SciPy to produce candidate rows, with no optimizer assumptions needed by the verification.

---

<a id="part-17"></a>

## 17. A two-point estimate for the distance measure

Zongzheng Zhang, Tsinghua University  
Further bounds for [PC-90962](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605)

Let $\Omega$ be a bounded convex open section of area $\pi$, $B$ the unit disk, $Q_\Omega$ the integral of the zero-trace solution to $(-\Delta+i\omega)u=1$, $k=\sqrt{\omega}$ and $d=P(\Omega)/(2\pi)-1$.

**Theorem.** For any such section,
$$
             \omega d\ge 45/8 \quad\Longrightarrow\quad
                        |Q_\Omega|<|Q_B|.                          \tag{OP1}
$$
For $k\ge K$ the threshold $45/8$ can be replaced by $D$ in each column.
$$
\begin{array}{c|rrrrrrrrrrr}
 K&30&40&48&64&96&128&200&400&800&4000&18000\\ \hline
 D&4&2.8&2.4&2&1.75&1.51&1.4&1.3&1.25&1.2&1
\end{array}
$$
In particular every convex nondisk satisfies strict comparison for $\omega\ge500000000$. Indeed in this range $k\ge18000$, and either $d\le2\cdot10^{-9}$, covered by [the radial extension estimate](sharper.md), or $\omega d>1$. The comparison for arbitrary convex nondisks at all frequencies remains open.

The main change from [the earlier inverse-frequency estimate](innerband.md) is to measure the probability that **two** points on specified inner layers are close. Their two angular variables can be integrated separately. This also lets us retain the sign of the two oscillating factors in the real resolvent estimate.

### 1. Reduction and phase

Write $r=1+d$, $\delta=r^2-1$, $z=k e^{i\pi/4}$, $F=z^2Q_\Omega/\pi$ and denote the disk value by $F_B$. By (IB1) of [the earlier estimate](innerband.md) we can assume $kd<0.225$. For (OP1) this implies $k>25$. We work with $k\ge K\ge25$ and an upper bound $d_*$ for $d$, initially $0.225/K$. We prove the estimates first for polygons, using the notation and polygon approximation of that note.

Let $h$ be distance to the wall, $\mu=-\Delta h$, $R_s=(-\Delta_D+s)^{-1}$ with Dirichlet boundary condition, and $e=e^{-zh}$. From (IB3),
$$
 \begin{aligned}
 F&=1-\frac{2r}{z}+\frac1{\pi z}\int e^2\,d\mu
                  +\frac1\pi\langle e\mu,R_{ik^2}(e\mu)\rangle,\\
 |F-(1-2r/z)|&\le2\sqrt2(r/k)^2 .
 \end{aligned}                                                    \tag{OP2}
$$
The pairing is bilinear. Write $\phi=\arg F$. Then $0\le\phi\le f/(1-f)$ by the spectral representation and (OP2), where $f=\sqrt2 r/k+2\sqrt2(r/k)^2$. Use the following bounds for $\phi/2$ and the two moments defined in Section 4.
$$
\begin{array}{c|ccc}
 K&\beta&j_0&j_1\\\hline
 25\le K<128&0.033&0.203&0.139\\
 128\le K<4000&0.006&0.197&0.134\\
 K\ge4000&0.0005&0.194&0.132
\end{array}                                                       \tag{OP3}
$$

We need a slightly sharper disk bound. Use $W=zI_1(z)/I_0(z)-z+1/2$ and $|W|\le0.225/k$ for $k\ge7.5$ as in (IB2). For $E=W+1/(8z)$ the same Riccati equation gives
$$
 kE'=-(2z-1+W)E+\frac{W-2}{8z}.
$$
On $k\ge14$ the radial differential inequality has supersolution $0.22/k^2$ since
$0.22(\sqrt2-3/k-0.225/k^2)>(2+0.225/k)/8$.
The excess of $|E|$ over this bound decays at rate at least $1.33$, with initial excess at most $0.35/14$. Thus $|E|\le0.225/k^2$ for $k\ge25$. Now
$$
 F_B=(1-1/z)^2+\frac1{4z^3}-\frac{2E}{z^2}.
$$
The sine of the argument of the first term is between zero and $2/k$. Projecting onto that argument bounds the loss from the second term by $(1+2/k)/(4\sqrt2 k^3)$. Therefore
$$
 |F_B|\ge1-\frac{\sqrt2}{k}+\frac1{k^2}
           -\frac{0.177(1+2/k)+0.45/k}{k^3}.                      \tag{OP4}
$$

### 2. The linear correction

For $0\le l\le H<1/(2r)$ write $p(l)$ for the perimeter of $\{h>l\}$ divided by $2\pi$ and $a(l)$ for its area divided by $\pi$. By Section 2 of the earlier estimate, $p$ is concave, $p(l)^2-a(l)\le\delta$, and $1\le q(l)=-p'(l)\le p(l)^2/a(l)$ almost everywhere. Since $p(l)\le r-l$ we have $a(l)\ge1-2rl+l^2$, hence
$$
        0\le q(l)-1\le\epsilon=\frac{\delta}{1-2rH+H^2}.
$$
Here $q$ is taken nondecreasing. The image of $\mu$ under $h$ is $-2\pi\,dp$, with total mass $2\pi r$.

Replacing the image measure in the linear correction of (OP2) by $2\pi\,dl$ over the whole positive half-line gives $1/z^2$. On $[0,H)$ the difference has density $2\pi(q-1)$. Write $q(l)-1$ as the cumulative mass of a positive measure $\nu$ of mass at most $\epsilon$, allowing an initial atom. The correction from this difference equals
$$
             \frac1{z^2}\int_{[0,H)}(e^{-2zl}-e^{-2zH})\,d\nu(l).
$$
The projection of $-i e^{-2zl}$ onto $\phi$ is $-e^{-\sqrt2 kl}\sin(\sqrt2 kl+\phi)$, at most $e^{-\pi+\phi}<0.05$. Also
$$
             1-2r/z+1/z^2=(1-r/z)^2+i\delta/k^2 .
$$
Bounding the two tails at $H$ separately, we obtain
$$
 \operatorname{Re}\left[e^{-i\phi}
    \left(1-2r/z+\frac1{\pi z}\int e^2\,d\mu\right)\right]
 \le 1-\frac{\sqrt2 r}{k}
  +\frac{1+1.07\delta+\epsilon/20+
                 (2rk+\sqrt2+\epsilon)e^{-\sqrt2 kH}}{k^2}.          \tag{OP5}
$$

### 3. Close pairs from two inner layers

Choose coordinates in which the outer support function $H_0$ has no first harmonics. Write $H_l$ for the support of the closed inner body at distance $l$. Put
$$
 R=1-H-\sqrt{3\delta/2},\qquad
 S=\sqrt{4\delta/3+2(\epsilon H)^2}.
$$
In the cases used below $R>0$. With normalized angular measure $d\theta/(2\pi)$,
$$
                      H_l\ge R,\qquad \|H_l'\|_2\le S.             \tag{OP6}
$$
Indeed the original body contains the centered disk of radius $r-\sqrt{3\delta/2}$ by the support-function estimate of [Section 2](innerband.md). The nonnegative difference $H_0-l-H_l$ has mean $r-l-p(l)\le\epsilon l$, so the first Fourier coefficient of $H_l$ has modulus at most $\epsilon l$. For all higher harmonics Parseval and the support area identity give
$\sum_{|n|\ge2}(n^2-1)|(H_l)_n|^2=p(l)^2-a(l)\le\delta$.
This proves (OP6).

At almost every level $l<H$, the disintegration of $\mu/(2\pi)$ with respect to $dl$ is a measure $M_l$. By the segment calculation in [the earlier estimate](innerband.md), each vertex of exterior angle $\alpha$ carries weight $2\tan(\alpha/2)/(2\pi)$. Thus $M_l=N_l+E_l$, where $N_l$ assigns $\alpha/(2\pi)$ at that vertex, and $E_l\ge0$ has mass at most $\epsilon$. The probability $N_l$ is the law of the support point
$$
 X_l(\theta)=H_l(\theta)n_\theta+H_l'(\theta)t_\theta
$$
for uniform $\theta$, with $n_\theta=(\cos\theta,\sin\theta)$ and $t_\theta$ its positive unit tangent. Directions normal to edges have measure zero.

Fix $b<R$. For two such levels $l,l'$ and $0\le w\le b$, we claim
$$
 (M_l\otimes M_{l'})\{|x-y|\le w\}\le
         A w+B_*,\qquad
 A=\frac1{\pi R\sqrt{1-(b/(2R))^2}},\qquad
 B_*=\frac{2S}{\pi R}+\epsilon+\epsilon^2.                            \tag{OP7}
$$
First sample $x=X_l(\theta),y=X_{l'}(\psi)$ with independent uniform angles. Consider the orientation $0\le\Delta=\psi-\theta\le\pi$ modulo $2\pi$. Projection onto the tangent of the midpoint angle gives
$$
 w\ge 2R\sin(\Delta/2)+(H_{l'}'(\psi)-H_l'(\theta))\cos(\Delta/2)
$$
whenever $|x-y|\le w$. Put $\Delta_0=2\arcsin(w/(2R))$. If $\Delta>\Delta_0$, concavity of sine gives
$$
 R(\Delta-\Delta_0)\le H_l'(\theta)-H_{l'}'(\psi).
$$
The antipodal endpoint cannot occur. At least one of $H_l'(\theta)$ and $-H_{l'}'(\psi)$ must be at least $R(\Delta-\Delta_0)/2$. For fixed $\theta$ the first alternative allows length at most $2(H_l'(\theta))_+/R$ in $\psi$ above the threshold angle. For fixed $\psi$ the second allows length at most $2(-H_{l'}'(\psi))_+/R$ in $\theta$. The reverse orientation gives the other two signs. Altogether the probability is at most
$$
                 \Delta_0/\pi+
                 \frac{\|H_l'\|_1+\|H_{l'}'\|_1}{\pi R}
                 \le Aw+\frac{2S}{\pi R}.
$$
For either mixed term fix the point sampled from the extra measure. The other point must have a normal $n$ with $x_{\rm fixed}\cdot n\ge R-b>0$, so its probability under uniform normals is at most $1/2$. The two mixed terms and the extra-extra term therefore cost at most $\epsilon+\epsilon^2$. This proves (OP7). Independently $|x-y|\ge|l-l'|$ since $h$ is 1-Lipschitz.

**Removing common low harmonics.** We will use a refinement in the last row only. For an integer $n\ge1$ let $U$ be the sum of modes $2\le |j|\le n$ of $H_0$. In (OP7) one may replace $R,S$ by
$$
 \begin{aligned}
 R_n&=R-\sqrt{\delta\sum_{j=2}^n\frac{2j^4}{j^2-1}},\\
 S_n&=\sqrt{\frac{(n+1)^2}{(n+1)^2-1}\delta
                          +2(\epsilon H)^2\sum_{j=1}^n j^2}
 \end{aligned}
$$
provided $b<R_n$. Indeed $R-R_n$ bounds $\|U''\|_\infty$ by Cauchy–Schwarz on the outer support coefficients. In the midpoint projection, split $H_l'=U'+(H_l-U)'$ on each layer. The common part costs at most $(R-R_n)\Delta\cos(\Delta/2)\le 2(R-R_n)\sin(\Delta/2)$, absorbed by replacing $R$ by $R_n$. Each remaining derivative has normalized $L^2$ norm at most $S_n$. For $1\le |j|\le n$ the coefficient of $H_l-U$ is bounded in modulus by $\epsilon l$ using the same nonnegative support difference as before. For higher modes apply Parseval with $j^2/(j^2-1)\le(n+1)^2/((n+1)^2-1)$. The remainder of the argument is unchanged. The original estimate is $n=1$.

### 4. The real kernel and its two moments

Set $t=kh(x)/\sqrt2$, $s=kh(y)/\sqrt2$ within this section. Put
$$
 g(t)=e^{-t}\cos(t+\pi/8+\phi/2),\qquad
 G(t,s)=g_+(t)g_+(s)+g_-(t)g_-(s),
$$
where $g_+,g_-$ are the nonnegative positive and negative parts. The eigenvalue inequality in (IB9), before the last symmetrization, gives
$$
 \operatorname{Re}\left(e^{-i\phi}\langle e\mu,R_{ik^2}(e\mu)\rangle\right)
                 \le\sqrt2\langle g\mu,R_{k^2}(g\mu)\rangle .
$$
The kernel on the right is positive, so we may discard opposite-sign products. Define
$$
 \mathcal K(u)=\int_0^\infty e^{-u\cosh v}\,dv,\qquad
 H_{t,s}(u)=\mathcal K(u)-\mathcal K(u+2\sqrt2\min(t,s)).
$$
By reflection in a supporting line closest to the point of smaller height, the real kernel at $(x,y)$ is at most $H_{t,s}(k|x-y|)/(2\pi)$. This is the half-plane comparison of [Section 4](innerband.md) with the choice allowed at either point.

For precision, on polygons this comparison holds also as a kernel bound on the line measures. On rectangles of Borel sets take the pairing of the real resolvent between the two corresponding restrictions of $\mu$. These values are nonnegative and bounded by the integrals of the free kernel against $\mu\otimes\mu$, by the weak comparison and trace argument there. The latter is a finite measure by local logarithmic integrability on the segments. The rectangle pairings thus give a linear functional on rectangle step functions bounded by their norm in $L^1$ of that finite measure, using a disjoint rectangular refinement. By density the functional is represented by a density between zero and one. The same argument comparing on rectangles with each edge half-plane gives all the half-plane upper bounds simultaneously almost everywhere, since the edge list is finite. Bounded loads can also be approximated by simple functions in the line trace pairing. This justifies choosing the reflecting line after fixing the pair.

Write $a=\sqrt2|t-s|$ and define
$$
   M_j(t,s)=\int_a^\infty u^j(-H_{t,s}'(u))\,du,\qquad
   J_j=\int_0^\infty\int_0^\infty G(t,s)M_j(t,s)\,dt\,ds
            \quad (j=0,1).
$$
The bounds $J_0\le j_0$, $J_1\le j_1$ of (OP3) are proved in Section 5. The derivative has the indicated sign by the integral representation. For $h(x),h(y)<H$, integrate the kernel by layers. Below $a$ the ball probability vanishes. From $a$ to $kb$ apply (OP7) at radius $u/k$, and above $kb$ use total mass at most $(1+\epsilon)^2$. The resulting bound on the double layer integral of $H_{t,s}(k|x-y|)$ is
$$
            B_* M_0(t,s)+A M_1(t,s)/k+(1+\epsilon)^2\mathcal K(kb).
$$
The diagonal $t=s$ has two-dimensional measure zero. Each differential $d\mu$ disintegrates as $2\pi\sqrt2\,dM_l\,dt/k$ in the shallow region. Also $\iint G\le1$.

When at least one height is at least $H$, write $u=k|x-y|$. Then
$G(t,s)\le e^{-t-s}\le e^{-\sqrt2 kH+u/\sqrt2}$.
The function $\mathcal K(u)e^{u/\sqrt2}$ is decreasing and has integral at most $\pi/[2(1-1/\sqrt2)]$, by integrating first in $u$ and using $\int_0^\infty(\cosh v)^{-1}dv=\pi/2$. Thus the global ball bound $\mu(B(x,w))\le2\pi w$ from (IB7) bounds its integral in $y$ by $2\pi/k$ times that one-dimensional integral. Using total mass $2\pi r$ for $x$ and $2\sqrt2\pi/[2(1-1/\sqrt2)]<16$ gives
$$
 \begin{aligned}
 \frac{k^2}{\pi}\operatorname{Re}
    \left(e^{-i\phi}\langle e\mu,R_{ik^2}(e\mu)\rangle\right)
  &\le4\sqrt2\left(B_* j_0+\frac{A j_1}{k}
                       +(1+\epsilon)^2\mathcal K(kb)\right)\\
  &\quad+16rk e^{-\sqrt2 kH}.
 \end{aligned}                                                     \tag{OP8}
$$

### 5. Certification of the moments

The [verification program](verify_outer2.py) uses only integer and rational arithmetic. Here we describe its continuous-integral bounds. For $c=\cosh v$, let $m=\min(t,s)$ and $u=|t-s|$. Direct integration gives
$$
 \begin{aligned}
 M_0(t,s)&=\int_0^\infty e^{-\sqrt2 cu}(1-e^{-2\sqrt2 cm})\,dv,\\
 M_1(t,s)&=\int_0^\infty e^{-\sqrt2 cu}(1-e^{-2\sqrt2 cm})
                               (\sqrt2 u+1/c)\,dv .
 \end{aligned}
$$
Restrict $t,s\le10$ and $v\le9$. For $t>10$ or $s>10$, use $G\le e^{-t-s}$, dropping the exponential of the other variable. Integrating in that variable over both directions gives bounds $\pi/\sqrt2$ and $2\sqrt2$ respectively by the preceding formulas, dropping the reflection factor $1-e^{-2\sqrt2 cm}$. Hence the tails are at most $\sqrt2\pi e^{-10}$ and $4\sqrt2 e^{-10}$. For $v>9$, integrate over $m,u\ge0$ with multiplicity two and $G\le e^{-2m}$. Since $c\ge e^v/2$, the respective tails are bounded by $\sqrt2 e^{-9}$ and $2\sqrt2 e^{-18}$.

Use a time mesh of length $h_*=1/320$. On the $i$th cell let $g_i$ be an upper bound on one of $g_+,g_-$. Use the exponential at the left endpoint and the cosine at the midpoint with phase $\pi/8+\beta/2$, enlarged in either sign by $h_*/2+\beta/2$ and the rounding allowance for $\pi/8$. This follows from the unit Lipschitz bound. The cosine Taylor polynomial through degree 68 has error at most $11^{69}/69!<10^{-15}$. All terms use directed rounding.

On a $v$ cell of length $1/80$ take lower and upper bounds $c_0,c_1$ for $\cosh v$, and set $\alpha=\sqrt2 c_0$. Use the smaller parameter for $e^{-\alpha u}$ and the larger in the reflection factor. Integrate first on $t\le s$ and double. For $t$ in cell $i$ the reflection factor is bounded by
$$
                 p_i=1-e^{-2\sqrt2 c_1(i+1)h_*}.
$$
Set $q=e^{-\alpha h_*}$ and write $h=h_*$ for the next formulas. Define
$$
 \begin{aligned}
 A_0&=(1-q)/\alpha,\qquad A_1=(1-(1+\alpha h)q)/\alpha^2,\\
 E_0&=h/\alpha-(1-q)/\alpha^2,\\
 E_1&=h/\alpha^2-(2-(2+\alpha h)q)/\alpha^3 .
 \end{aligned}
$$
Here $A_j$ integrates $u^j e^{-\alpha u}$ over $[0,h]$, and $E_j$ includes an extra factor $h-u$ for a diagonal cell. For two distinct cells $i<l$ put $n=l-i-1$. Their integrals in $dt\,ds$ are $q^n A_0^2$ and $q^n(2A_0A_1+nh A_0^2)$ by writing $s-t=nh$ plus two cell offsets. In particular define
$$
       z_i=\sum_{l>i}g_l q^{l-i-1},\qquad
       w_i=\sum_{l>i}(l-i-1)g_l q^{l-i-1}.
$$
These are bounded by backward recurrence from the last cell, rounding up at each step. The two sums over the triangle for this sign are
$$
 \begin{aligned}
 V_0&=\sum_i p_i g_i(g_iE_0+z_i A_0^2),\\
 V_1&=\sum_i p_i g_i(g_iE_1+2z_i A_0 A_1+w_i h A_0^2).
 \end{aligned}
$$
Add the two signs. The contributions to $J_0,J_1$ from this $v$ cell are bounded by $2/80$ times $V_0$ and $\sqrt2 V_1+V_0/c_0$, respectively. In the verifier $\alpha$ is rounded down before integration, the parameter in $p_i$ up. For $A_j$ use the lower exponential bound and for $E_j$ the upper. The integer sums for $p_i g_i^2,p_i g_i z_i,p_i g_i w_i$ have scale $10^{45}$ before division. The [run record](verify_outer2-output.txt) gives the resulting upper bounds in millionths.

### 6. Finishing the comparison

Combine (OP4), (OP5), (OP8), and $\mathcal K(x)\le e^{-x}\sqrt{\pi/(2x)}$ from $\cosh v\ge1+v^2/2$. The result is
$$
     k^2(|F|-|F_B|)\le-\sqrt2 kd+L_2\sqrt d+L_1d+L_0/k ,
$$
with $R=R_n$, $S=S_n$ in (OP7). Here for $0<d\le d_*$, admissible coefficients are
$$
\begin{aligned}
 L_2&=\frac{8\sqrt2 j_0 S_n}{\pi R_n\sqrt d},\\
 L_1&=\frac{1.07\delta+\epsilon/20+4\sqrt2 j_0(\epsilon+\epsilon^2)}{d},\\
 L_0&=4\sqrt2 j_1 A+0.177(1+2/k)+0.45/k\\
    &\quad+k(18rk+\sqrt2+\epsilon)e^{-\sqrt2 kH}
        +4\sqrt2 k(1+\epsilon)^2\sqrt{\frac{\pi}{2kb}}e^{-kb}.
\end{aligned}
$$
All three coefficients may be evaluated at $d=d_*$ and $k=K$. Indeed $\delta/d$ and $\epsilon/d$ increase, $R$ decreases with $d$, and $KH,Kb>2$ ensure the exponential terms decrease with $k$.

For all rows except the last take $n=1$ and start with $d_*=0.225/K$. For $K=18000$ take $n=10$ and start with $d_*=1.2/K^2$ by the preceding row. For each entry $D$ of the last column, the verifier checks
$$
             (\sqrt2-L_1/K)D-L_0>L_2\sqrt D .
$$
Dividing by $D$ shows that strict comparison holds throughout the row whenever $k^2d\ge D$. Thus before testing the next entry, we may reduce $d_*$ to $\min(d_*,D/K^2)$.
$$
\begin{array}{r|rr|l}
 K& H& b & D \text{ in order}\\\hline
 25&0.290&0.350&5.625\\
 30&0.265&0.320&4.40,\ 4\\
 40&0.225&0.260&3.20,\ 2.8\\
 48&0.200&0.240&2.75,\ 2.4\\
 64&0.160&0.190&2.30,\ 2.02,\ 2\\
 96&0.120&0.135&1.92,\ 1.75\\
 128&0.095&0.110&1.66,\ 1.51\\
 200&0.065&0.075&1.52,\ 1.4\\
 400&0.037&0.041&1.37,\ 1.3\\
 800&0.020&0.022&1.30,\ 1.25\\
 4000&0.005&0.0055&1.22,\ 1.2\\
 18000&0.0015&0.002&1
\end{array}
$$
All bounds on the coefficients are uniform over polygons with the stated restrictions. As in [Section 5 of the earlier estimate](innerband.md), approximate an arbitrary convex closure by polygons of area $\pi$. The perimeter and the solution integrals converge. The displayed bound on $k^2(|F|-|F_B|)$ passes to the limit with a strict margin at the target, including $k^2 d=D$. If necessary increase $d_*$ slightly during approximation and then take its original value, since the comparisons and auxiliary tests are strict. This proves (OP1) and the subsequent thresholds.

Run the following command from this directory with Python 3.10 or newer and assertions enabled.

    python -I -B verify_outer2.py

The only local dependency of the verifier is [verify_stronger.py](verify_stronger.py) for the integer scale, rounding and exponential bounds. The rational bracket for $\pi$ is checked by the alternating series in Machin’s formula. The analytical reduction uses the previously verified estimates (IB1)–(IB3) and the universal cutoff also uses [the radial extension theorem](sharper.md).

---

<a id="part-18"></a>

## 18. Uniform stability of the circular pipe and a high-frequency inequality

Zongzheng Zhang, Tsinghua University  
Research note for [Physics Commons PC-90962](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90962)

**Abstract.** We prove strict optimality of the disk among all sufficiently near-circular convex sections, with one neighborhood for every forcing frequency. We also prove strict global optimality for all sufficiently high frequencies. An explicit weight in the quadratic deficit accounts for angular waves both longer and shorter than the oscillatory boundary layer. It leads to a sharp two-scale lower bound in terms of perimeter excess. The near-disk theorem uses an integer interval calculation on a bounded set of frequencies and modes. The global high-frequency result requires no computer check. The original comparison for arbitrary convex sections at intermediate frequencies remains open here.

### 1. Results

We study the question of Xinglang Zhang and Zhiqing Cui [1]. For a bounded open convex set $\Omega\subset\mathbb R^2$ of area $\pi$, write $B$ for the open unit disk and put
$$
 s=i\omega,\quad k=\sqrt\omega,\quad
 (-\Delta+s)u=1,\qquad u\in H^1_0(\Omega),\qquad Q_\Omega=\int_\Omega u .
$$
We include $\omega=0$ by continuity. Set
$$
 d=\frac{P(\Omega)}{2\pi}-1,\qquad
 G_\Omega(k)=1-\frac{|Q_\Omega|^2}{|Q_B|^2} .
$$
Here $P$ is perimeter. The flows are complex amplitudes. The quantity compared is the modulus after integration.

**Theorem 1.** There are absolute positive constants $d_0,c,C$ such that, for $d\le d_0$ and every $k\ge0$, centering at the centroid and writing the radial boundary as $1+f(\theta)$ gives
$$
 c\sum_{|m|\ge2}\frac{m^2|f_m|^2}{1+k+|m|}
 \ \le\ G_\Omega(k)\ \le\
 C\sum_{|m|\ge2}\frac{m^2|f_m|^2}{1+k+|m|}. \tag{1}
$$
We use $f_m=\langle f e^{-im\theta}\rangle$, with brackets denoting the angular average. In particular every nondisk in this neighborhood has strictly smaller flow amplitude. No smoothness of the convex boundary is assumed.

**Theorem 2.** There exist absolute $K,c>0$ such that for every $k\ge K$ and every such convex section with $d>0$,
$$
 G_\Omega(k)\ge c\min\left\{1,\frac{d}{1+k+d^{-1/2}}\right\}. \tag{2}
$$
For $0<d\le d_0$ the same bound holds for every $k\ge0$, and this dependence on $d,k$ is sharp up to constant factors along a sequence of smooth strictly convex sections with $d\downarrow0$.

The constants $K,d_0$ in these statements are not optimized or numerically specified. In particular the value $k=48$ below separates two methods for proving the sign of a second variation. It is not claimed as the global threshold $K$.

**Relation to the problem.** The proposers [1] excluded several regions, including $k d\ge18$. This leaves $k$ unbounded when $d\to0$. Equations (1) and (2) rule out such an escaping sequence even for varying, nonsmooth shapes. For arbitrary $k$ one still needs a comparison in a bounded regime away from the disk. The proof uses the distance comparison in [1] for sections of bounded perimeter, with details recalled below.

### 2. The frequency-dependent shape coefficient

Take $k>0$, $z=k e^{i\pi/4}$. For $j=0,1,\ldots$ put
$$
 v_j(r)=I_j(zr)/I_j(z),\qquad D_j=v_j'(1),\qquad
 q=\frac{I_1(z)}{zI_0(z)},\qquad A=\frac{\pi q^2}{Q_B}.
$$
Here $I_j$ is the modified Bessel function defined by the regular series
$I_j(z)=\sum_{l\ge0}(z/2)^{2l+j}/(l!(j+l)!)$. None of the denominators vanish. A zero of $I_j(z)$ would give a nonzero homogeneous Dirichlet solution on the disk, excluded by the energy identity. Also $\operatorname{Re}Q_B=\int_B|\nabla u|^2>0$. Direct differentiation of the series gives
$$
 \begin{aligned}
 u_B&=(1-v_0)/s,\quad u_B'(1)=-q,\quad u_B''(1)=q-1,\\
 Q_B&=\pi(1-2q)/s=\pi I_2(z)/(sI_0(z)),\\
 D_j&=j+\frac{i\omega}{D_{j+1}+j+1},\qquad
 q=(D_1+1)^{-1},\qquad A=(D_2+2)/(D_1+1).
 \end{aligned}\tag{3}
$$
All expressions involving $D_j,q,A$ have regular limits at zero, respectively $j,1/2,2$.

Let $g$ be a real mean-zero trigonometric polynomial. The boundary
$$
 R_\epsilon(\theta)=\sqrt{1-\epsilon^2\langle g^2\rangle}+\epsilon g(\theta)
$$
preserves the area. For each fixed $k$,
$$
 \frac{Q_{\Omega_\epsilon}}{Q_B}
 =1-2\epsilon^2 A\sum_{m\ne0}(D_{|m|}-D_1)|g_m|^2+O(\epsilon^3). \tag{4}
$$
Indeed write $u_B+\epsilon u_1+\epsilon^2 u_2$ with homogeneous Helmholtz corrections. The first has boundary data $qg$ at $r=1$, hence derivative $q\sum D_{|m|}g_m e^{im\theta}$. The second has data
$$
 -q\langle g^2\rangle/2-(q-1)g^2/2-g\partial_r u_1(1,\theta).
$$
Their extensions are finite sums of regular modes on a neighborhood of the closed disk. Taylor expansion leaves boundary data of order $\epsilon^3$ on the new domain. The error is bounded by this order throughout by subharmonicity of its squared modulus. The disk integral of a homogeneous correction equals $2\pi q$ times its constant boundary coefficient. The signed thin annulus contributes $\epsilon^2\pi q\langle g^2\rangle+O(\epsilon^3)$, from the boundary value of $u_1$ and slope of $u_B$. Combining gives (4), since $D_1=1/q-1$. At $k=0$ use $v_j=r^j$.

We prove the following uniform estimates, writing $X\asymp Y$ for positive upper and lower bounds on $X/Y$ by absolute constants. For all $m\ge2$ and $k\ge0$,
$$
 \operatorname{Re}\{A(D_m-D_1)\}\asymp |A(D_m-D_1)|
 \asymp\frac{m^2}{1+k+m}. \tag{5}
$$
The sign is substantive because both factors are complex. A separate argument in §5 will make the expansion uniform when the boundary profile and frequency vary together.

### 3. Analytic estimate for large frequency

Write $t=-\log r$, $V_j(t)=v_j(e^{-t})$ and $\lambda_j=\sqrt{j^2+i k^2}$ with positive real part $a_j$. Then
$$
 -V_j''+(j^2+i k^2e^{-2t})V_j=0,\qquad V_j(0)=1,\quad -V_j'(0)=D_j .
$$
For $j\ge1$, $V_j$ decays at infinity. Its squared modulus is a convex combination of $e^{-(2j+4n)t}$, $n\ge0$. To see this put $L=r\partial_r$, $y=I_j(zr)$, $p=|y|^2$. The equation $L^2y=(j^2+i k^2r^2)y$ gives
$$
 (L^3-4j^2L)p=4k^2r^2\operatorname{Im}(\bar y Ly),\qquad
 (L-2)(L^3-4j^2L)p=4k^4r^4p .
$$
By conjugation only powers $r^{2j+4n}$ occur. The ratio of successive coefficients at index $n\ge1$ is
$k^4/[16n(j+n)(j+2n)(j+2n-1)]$, which proves the claim. Thus $|V_j|\le e^{-jt}$. For $m\ge2$ the same expansion gives
$$
 \|e^t V_m\|_2\le\sqrt3\,\|e^{-t}V_m\|_2 \tag{6}
$$
by comparing each pair of integrals. Norms in this section use $dt$. Integration of the equation against $\overline V_j$ also yields
$$
 \operatorname{Re} D_j\ge j,\quad
 \operatorname{Im}D_j=k^2\|e^{-t}V_j\|_2^2,\quad
 |D_j-j|\le\frac{k^2}{2j+2} . \tag{7}
$$
The first bound follows by completing the square with $V_j'+j V_j$, the last from (3) and the first.

Assume $k\ge48$. Comparing $V_j$ with $E_j=e^{-\lambda_j t}$ by the Wronskian gives
$$
 |D_j-\lambda_j|\le k^2\int_0^\infty(1-e^{-2t})e^{-a_jt}\,dt
 =\frac{2k^2}{a_j(a_j+2)}\le4 .
$$
This gives $|D_1|\le1.09k$ and
$$
 |A-1|\le\frac{9+3/(\sqrt2 k)}{k-5}<0.211,\qquad |A|\le1.211, \tag{8}
$$
using $|\lambda_2-\lambda_1|=3/|\lambda_2+\lambda_1|$ and $a_j\ge k/\sqrt2$. For $m>2k$, $\operatorname{Re}(D_m-D_1)\ge m-1.09k>0.455m$ and $|D_m-D_1|\le m+k^2/(2m+2)+1.09k<1.68m$. The real part in (5) is at least $(0.455-0.211\cdot1.68)m>0.10m$, proving (5) in this case.

For $2\le m\le2k$ the Wronskian between the two exact modes gives
$$
 D_m-D_1=(m^2-1)\int_0^\infty V_m V_1\,dt . \tag{9}
$$
To estimate the integral, put $W_j=V_j-E_j$ and
$$
 \mathcal E_j^2=\int_0^\infty\left(|W_j'|^2+(j^2+k^2e^{-2t})|W_j|^2\right)dt .
$$
Its zero-boundary equation has forcing $i k^2(1-e^{-2t})E_j$. Testing against its conjugate, using the modulus of the form and Cauchy–Schwarz with weight $k^2e^{-2t}$, gives
$$
 \mathcal E_j\le\sqrt2 k\left(\int_0^\infty(e^t-e^{-t})^2 e^{-2a_j t}\,dt\right)^{1/2}
 =\frac{\sqrt2 k}{\sqrt{a_j(a_j^2-1)}}\le \frac{2.4}{\sqrt k}.
$$
Consequently $\|e^{-t}W_j\|_2\le 2.4 k^{-3/2}$. Also
$\|e^t E_1\|_2\le0.86/\sqrt k$ and, by (6),
$\|e^t V_m\|_2\le\sqrt3(2^{-1/4}+2.4/k)/\sqrt k\le1.55/\sqrt k$.
Expanding the difference as $W_1 V_m+E_1 W_m$ shows
$$
 \left|\int V_m V_1\,dt-\frac1{\lambda_m+\lambda_1}\right|
 \le\frac{2.4(1.55+0.86)}{k^2}<\frac{5.79}{k^2}.
$$
The sum $\Lambda=\lambda_m+\lambda_1$ has argument in $[0,\pi/4]$ and $\sqrt2 k\le|\Lambda|<3.05k$. Hence
$$
 \left|A\int V_m V_1\,dt-\frac1\Lambda\right|
 \le \frac{0.211+1.211(3.05)(5.79)/48}{|\Lambda|}
 <\frac{0.66}{|\Lambda|}.
$$
The real part is therefore at least $(1/\sqrt2-0.66)/|\Lambda|>0.04/|\Lambda|$, so (9) gives (5) also here. This proof for $k\ge48$ uses only analytic estimates.

### 4. Certified comparison for bounded frequencies

It remains to consider $0\le\omega\le2304$. The finite integer certificate [verify_hessian.py](verify_hessian.py) establishes throughout this interval that
$$
 |D_1|<51,\qquad \operatorname{Re} A>1/2,\qquad
 2|\operatorname{Im} A|<\operatorname{Re} A . \tag{10}
$$
It also verifies for $2\le m\le99$ that
$$
 2\operatorname{Re}(D_m-D_1)>|\operatorname{Im}(D_m-D_1)|. \tag{11}
$$
These imply strict positivity in (5) for these finitely many modes, hence the uniform bounds there by continuity and compactness. For $m\ge100$, (7) gives $|(D_m-D_1)-m|<63$. Thus
$$
 \operatorname{Re}\{A(D_m-D_1)\}\ge\operatorname{Re} A\,(m-1.5\cdot63).
$$
Continuity of $A$ on the compact interval also gives the upper bound in (5).

We detail the certificate so the finite check can be reproduced independently. Divide $[0,2304]$ into 9216 closed intervals of width $1/4$. At each midpoint $w$ start with the disk of center 160 and radius $w/322$ for $D_{160}$, using (7). Descend by (3). If the denominator has disk center $a+ib$ and radius $r$, the new radius before rounding can be taken as
$$
 \frac{wr}{a^2+b^2-r(|a|+|b|)} .
$$
This follows by subtracting reciprocals. Every denominator is verified positive. The program stores multiples of $10^{-15}$, rounding each new center coordinate down, the radius up, and adding two grid units to the radius for center rounding.

For $\omega$ within $\delta=1/8$ of $w$, applying the Wronskian to the two frequencies and (7) gives
$$
 |D_j(\omega)-D_j(w)|\le\delta\sqrt{Y_j(\omega)Y_j(w)},\qquad
 Y_j(\omega)=\int_0^\infty e^{-2t}|V_j(t;\omega)|^2\,dt .
$$
Here the frequency argument denotes $\omega$, so $Y_j(\omega)=\operatorname{Im}D_j(\omega)/\omega$ for $\omega>0$. We have $Y_j\le1/(2j+2)$. If $w>\delta$, bounding $\operatorname{Im}D_j(\omega)$ by $\operatorname{Im}D_j(w)$ plus the left side gives the additional bound
$$
 |D_j(\omega)-D_j(w)|\le
 \delta\,\operatorname{Im}D_j(w)/(w-\delta).
$$
Indeed the square of the left side, denoted $x^2$, satisfies
$x^2\le\delta^2 b(b+x)/(w(w-\delta))$ with $b=\operatorname{Im}D_j(w)$, whose positive root is the claimed bound. The program uses the smaller applicable upper bound to enlarge the disk at each mode. Finally it multiplies $(D_2+2)\overline{(D_1+1)}$ using an enclosing disk, then checks (10) and (11) by integers only. No interpolation of sampled signs is used.

### 5. A uniform error bound for Lipschitz graphs

For a real periodic $h$ write
$$
 N_k(h)=\sum_{m\in\mathbb Z}\frac{(1+m^2)|h_m|^2}{1+k+|m|},
 \qquad \delta_h=\|h\|_\infty+\|h'\|_\infty.
$$
Constants in estimates below are absolute. For area-preserving perturbations write $f=g+b$ with $\langle g\rangle=0$ and $b=\sqrt{1-\langle g^2\rangle}-1$. We will prove for all sufficiently small $\delta_g$, uniformly in $k$,
$$
 \frac{Q_\Omega}{Q_B}=1-2 A\sum_{m\ne0}(D_{|m|}-D_1)|g_m|^2
                         +O(\delta_g N_k(g)). \tag{12}
$$
Only a radial Lipschitz graph is required in this step.

**Extension of the boundary motion.** Choose a smooth cutoff $\chi(r)$ vanishing for $r\le1/2$ and equal to one near one. Choose a smooth compactly supported kernel $\varphi$ on the real line of integral one. Move a point radially by
$$
 H(r,\theta)=\chi(r)\int_{\mathbb R}\varphi(y) f(\theta+(1-r)y)\,dy .
$$
Write the map as $T=\operatorname{Id}+X$ with $X=H e_r$, and set $M=\nabla X$. We have $\|M\|_\infty\le C\delta_f$, so for small $\delta_f$ this is a bi-Lipschitz map onto the required section by strict radial increase. For any fixed $b_0>0$,
$$
 \int_B e^{-b_0 k(1-r)} |M|^2\,dx\le C_{b_0}N_k(f). \tag{13}
$$
Indeed the Fourier multipliers for $H,\partial_r H,\partial_\theta H$ are bounded by $C(1+|m|)/(1+|m|(1-r))^2$, since the kernel and its first moment have rapidly decreasing Fourier transforms. Parseval and integration in $1-r$ prove the estimate, using the smaller of the exponential and rational integral bounds. The cutoff keeps polar coordinate factors bounded.

**An energy expansion.** Write $J=\det(I+M)$ and $P=J(I+M)^{-1}(I+M)^{-T}$. Use bilinear forms, with no complex conjugation built into them,
$$
 a_f(y,v)=\int_B(P\nabla y\cdot\nabla v+s J yv).
$$
For $k\ge48$ let $y_f$ be the pullback of $1-su$ from $\Omega$ and use
$$
 \mathcal L_f(y)=a_f(y,y),\qquad y|_{\partial B}=1 .
$$
The solution is stationary for zero-trace variations. Testing against $y_f-1$ gives
$\mathcal L_f(y_f)=s\int_\Omega(1-su)$ and hence, at area $\pi$,
$$
 Q_\Omega=\pi/s-\mathcal L_f(y_f)/s^2 .
$$
For $k\le48$ instead take the pullback of $u$, with zero trace, and
$$
 \mathcal L_f(y)=a_f(y,y)-2\int_B Jy,\qquad Q_\Omega=-\mathcal L_f(y_f).
$$
Use the energy norm $\|v\|_k^2=\int_B(|\nabla v|^2+k^2|v|^2)$ on zero-trace functions. In either case $|a_f(v,\bar v)|\ge c\|v\|_k^2$ by the positive real gradient and positive imaginary mass terms, and the form is uniformly bounded. At zero use Poincaré's inequality.

Let $y_0$ be the unperturbed stationary function. For $k\ge48$,
$$
 |\nabla y_0|+k|y_0|\le C k e^{-k(1-r)/\sqrt2}\qquad(1/2\le r\le1).
$$
Indeed $y_0=I_0(zr)/I_0(z)$. The integrals
$I_j(z)=\pi^{-1}\int_0^\pi e^{z\cos x}\cos(jx)\,dx$ for $j=0,1$ follow from the series. They give $|I_j(zr)|\le C e^{r\operatorname{Re}z}/\sqrt k$ on the annulus. For the denominator, changing variables to $\sqrt k\,x$ in the integral for $\sqrt k e^{-z}I_0(z)$ gives a nonzero Gaussian limit by dominated convergence, using $1-\cos x\ge 2x^2/\pi^2$. Nonvanishing covers the remaining compact range. For $k\le48$ the unperturbed solution and gradient are bounded by (3) and continuity at zero.

Put $L=1$ for the low-frequency argument and $L=k$ for the high-frequency argument. Write $a_f=a_0+a_1+a_2+\cdots$ and similarly for $\mathcal L_f$, by degree in $M$ (indices here are degrees). At every point the coefficient of order $j=1,2$ is bounded by $C|M|^j$ and the remainder after degree two by $C\delta_f |M|^2$, by the inverse matrix expansion. Let $l_f(v)=\int_B Jv$ at low frequency and zero at high frequency, and expand it likewise. Define the linearized response $y_1$ of zero trace by
$$
 a_0(y_1,v)=l_1(v)-a_1(y_0,v).
$$
Using (13) and the bounds on $y_0$, we have
$$
 \begin{aligned}
 \|y_1\|_k+\|y_f-y_0\|_k &\le C L N_k(f)^{1/2},\\
 \|y_f-y_0-y_1\|_k &\le C\delta_f L N_k(f)^{1/2}.
 \end{aligned} \tag{14}
$$
In detail, the difference equation with form $a_f$ has right side
$(l_f-l_0)(v)-(a_f-a_0)(y_0,v)$. Cauchy–Schwarz bounds its norm by $C L N_k(f)^{1/2}$, using Poincaré for the low-frequency forcing. Subtract the equation for $y_1$. The coefficient remainders beginning at degree two supply an additional $\delta_f$, and the form difference on $y_1$ has the same small factor. Coercivity gives (14).

By stationarity and symmetry, $\mathcal L_f(y_f)=\mathcal L_f(y_0)-a_f(y_f-y_0,y_f-y_0)$. Thus
$$
 \mathcal L_f(y_f)-\mathcal L_0(y_0)
 =\mathcal L_1(y_0)+\mathcal L_2(y_0)-a_0(y_1,y_1)
       +O(\delta_f L^2 N_k(f)).
$$
Here the direct remainder on $y_0$ is bounded using (13) again. Divide by the appropriate factor from the formula for $Q_\Omega/Q_B$. At high frequency $|s^2 Q_B|\asymp k^2$ by (3), (8) and $|D_1-\lambda_1|\le4$. At bounded frequency $|Q_B|$ is bounded below. In the high-frequency expansion we always keep the area term fixed at $\pi/s$, even when evaluating the separate Taylor coefficients on auxiliary directions.

The resulting quadratic form is bounded by $C N_k(f)$ and its polar form by $C\sqrt{N_k(f)N_k(h)}$. The linear form depends only on the mean by rotational symmetry. Indeed for each fixed $k$ it is continuous on $H^1$ by (13) and Cauchy–Schwarz. One may average first on trigonometric polynomials and then pass by density. Its coefficient is $O(1/(1+k))$. For the latter, take $f=1$ in the linear coefficient. At high frequency the integral of the squared boundary layer is $O(1/k)$ after the division just described. At low frequency all terms are bounded.

Since $(1+k)(1+m^2)\ge1+k+|m|$ at integer $m$, we have $\langle g^2\rangle/(1+k)\le N_k(g)$. Now $|b|\le\langle g^2\rangle$, $N_k(b)\le\delta_g^2 N_k(g)$ and $\delta_f\le2\delta_g$. Replacing $f$ by $g$ in the quadratic form therefore incurs an error $O(\delta_g N_k(g))$. In the linear term replace $b$ by $-\langle g^2\rangle/2$ at cost $O(\delta_g^2 N_k(g))$. The combined homogeneous quadratic term is precisely (4) by evaluation on trigonometric polynomials. The form bounds and density in $H^1$ extend this identification to every Lipschitz $g$. This proves (12). Importantly, approximation is only used to identify the quadratic coefficient. The remainder estimate itself already holds for Lipschitz graphs.

### 6. Centering and the sharp perimeter scale

For convex domains of area $\pi$, $d\to0$ implies convergence to $B$ in Hausdorff distance after centering at the centroid. Indeed the diameters are at most half the perimeters, so every sequence has a Hausdorff convergent subsequence of closures by convex compactness. A lower-dimensional limit is impossible since its shrinking neighborhoods have vanishing area. Area, perimeter and the centroid are continuous at the full-dimensional limit, by convergence of indicators almost everywhere and the width formula for perimeter. Equality in planar isoperimetry identifies the limit. These facts also follow by taking uniformly convergent subsequences of the support functions, which are equibounded and equi-Lipschitz.

If $(1-\epsilon)B\subset\Omega\subset(1+\epsilon)B$, the radial function $R=1+f$ is Lipschitz since $1/R$ is the support function of the polar body. At differentiability points the distance from the origin to the supporting line is $R^2/\sqrt{R^2+(R')^2}\ge1-\epsilon$. Thus $\delta_f\to0$ with $\epsilon$. The centroid condition reads $\langle R^3 e^{i\theta}\rangle=0$, so $|g_1|=O(\langle g^2\rangle)$ by expanding about $1+b$. Hence for small $\delta_g$ the two first harmonics contribute at most $C\delta_g^2 N_k(g)$ to $N_k(g)$. The remaining sum in (1) is comparable to $N_k(g)$.

Finally $N_k(g)\le C\delta_g^2/(1+k)$ by Parseval. Taking the squared modulus in (12), we obtain
$$
 G_\Omega(k)=4\sum_{|m|\ge2}\operatorname{Re}\{A(D_{|m|}-D_1)\}|g_m|^2
             +O(\delta_g N_k(g)).
$$
Equations (5) and (12) prove Theorem 1 by taking the perimeter excess sufficiently small. The same argument restricted to $k\ge48$ uses §3 alone for the sign, without §4.

**A tail estimate for convex radial graphs.** Let $E=\langle (g')^2\rangle$. Expanding the perimeter integrand $\sqrt{R^2+(R')^2}$ and using area gives
$$
 d=\tfrac12(E-\langle g^2\rangle)+O(\delta_g E)\asymp E .
$$
For the comparison use the first harmonic estimate and the spectral gap for $|m|\ge2$. We claim that a fixed fraction of $E$ is carried by $|m|\le C E^{-1/2}$ when $E>0$ is small. Convexity is important here.

Specifically, $g''\le C$ in distributions with an absolute constant for these near-disks. To see this put $u=1/R$, a support function. The inequality $u''+u\ge0$ follows from $u(\theta+h)+u(\theta-h)\ge2\cos(h)\,u(\theta)$ by testing against nonnegative functions. Smooth $u$ by a positive periodic mollifier. The smooth reciprocals satisfy $(1/u)''\le 1/u+2(u')^2/u^3$, uniformly bounded by the Lipschitz and lower bounds. Pass to distributions. Thus $\sigma=C-g''$ is a positive measure with normalized Fourier coefficients $\sigma_0=C$, $\sigma_m=m^2g_m$ for $m\ne0$.

For each integer center $j$ and integer $N\ge1$ the Fejér kernel gives
$$
 \sum_{|m-j|\le N}|\sigma_m|^2
 \le 2\sum_{|m|<2N}\left(1-\frac{|m|}{2N}\right)|\sigma_m|^2
 \le 2(C^2+4N^2 E). \tag{15}
$$
Indeed use triangular weights centered at $j$, which are at least $1/2$ on this block. Their weighted sum is the double integral against the positive measure of the Fejér kernel at the angular difference times a unit phase. Removing the phase bounds it by the unshifted sum.

Take $N=\lceil E^{-1/2}\rceil$ and cover each tail $|m|\ge JN$ by consecutive blocks of length $N$. Equation (15) yields
$$
 \sum_{|m|\ge JN}m^2|g_m|^2
 \le \frac{C'}{N^2}\sum_{l\ge J}l^{-2}\le C'' E/J,\qquad J\ge2.
$$
Choose $J$ large and fixed. The first harmonics are negligible as above. Inserting the remaining energy in (1) proves (2) for small $d$, at all frequencies.

**Sharpness.** For $n\ge2$ take $g(\theta)=\alpha n^{-2}\cos(n\theta)$ with $\alpha=1/10$ and use the area correction $b$ from §5. The centroid is zero by symmetry and $R^2+2(R')^2-RR''>0$ since $R>\alpha\ge |R''|$. These smooth strictly convex sections satisfy $d\asymp n^{-2}$. Equation (1) gives $G_\Omega(k)\asymp d/(1+k+d^{-1/2})$ uniformly in $k$, proving the two-scale assertion.

### 7. Excluding high-frequency counterexamples globally

We give the estimates also for thin or nonsmooth sections, without any curvature lower bound. Write $r=P/(2\pi)=1+d$, $\rho$ for the inradius, $h(x)$ for distance to the boundary and $P(t)$ for the perimeter of $\{h>t\}$, set to zero at and after extinction. The distance is the infimum of distances to supporting lines, hence concave. By convex inclusion, the width formula and dilating about an incenter,
$$
 P(1-t/\rho)\le P(t)\le P \quad(0<t<\rho),\qquad
 \pi=\int_0^\rho P(t)\,dt,\qquad (2r)^{-1}\le\rho\le1/r . \tag{16}
$$
The equality is coarea and $|\nabla h|=1$ almost everywhere. Let $F_\Omega=s Q_\Omega/\pi$.

**Very large perimeter.** Let $\lambda$ run over the positive Dirichlet eigenvalues, with probability weights equal to the squared projections of the constant function divided by $\pi$. By spectral expansion and the triangle inequality,
$$
 1-|F_\Omega|\ge
 \mathbb E\left[1-\frac{k^2}{\sqrt{\lambda^2+k^4}}\right]
 \ge \tfrac12\mathbb E\left[\left(\frac{\lambda}{\lambda+k^2}\right)^2\right]
 =\frac1{2\pi}\int_\Omega w^2 .
$$
Here $w$ solves $(-\Delta+k^2)w=0$ with trace one. The scalar inequality follows by rationalizing. Comparing to the real exponential of minus $k$ times distance to each supporting line gives $w\ge e^{-kh}$ by the maximum principle. Integrating only to $\min(\rho/2,1/(2k))$ and using (16) yields
$$
 1-|F_\Omega|\ge\frac1{8e}\min\{1,r/k\}. \tag{17}
$$

**Bounded perimeter.** We recall the distance estimate of [1, §7]. For $z=k e^{i\pi/4}$ put $v=1-su$ and $e_z=e^{-zh}$. We have $|v|\le1$ by subharmonicity, equivalently by testing the bilinear weak equation with $\bar v(1-1/|v|)_+$ on $|v|>1$, extended by zero elsewhere, and taking the real part. The positive measure $\mu=-\Delta h$ projects under $h$ to $-dP(t)$, including any jump at $\rho$. Indeed for a smooth test $\psi$ supported in $(0,\infty)$,
$$
 \int_\Omega\psi(h)\,d\mu
 =\int_\Omega\psi'(h)|\nabla h|^2\,dx
 =\int_0^\infty\psi'(t)P(t)\,dt .
$$
One can smooth the compactly supported Lipschitz test in the first equality. The total mass is $P$ by (16), and the mass up to distance $t$ is at most $Pt/\rho$.

The distributional chain rule gives $(-\Delta+s)e_z=-z e_z\mu$, obtained by testing the equation for $h$ against the product of $e_z$ and a smooth compactly supported test. Pairing $v-e_z$ with the solution $u$ by bilinear symmetry and integrating $e_z$ by coarea then gives
$$
 \int_\Omega(v-e_z)=z\int_\Omega u e_z\,d\mu,\qquad
 \int_\Omega v=P/z-z^{-1}\int_\Omega v e_z\,d\mu .
$$
For the measure pairing, $u$ is continuous up to the boundary with zero boundary values. Indeed the forcing $-\Delta u=v$ is bounded, and comparison of the real and imaginary parts with the quadratic barrier $t(D-t)/2$ between a supporting line and a parallel line at distance $D$ greater than the diameter gives boundary continuity. Uniform and $H^1_0$ approximation by smooth interior tests follows by zero extension, shrinking the support toward an interior point and mollification. This justifies the identity also at corners.

With $\operatorname{Re}z=k/\sqrt2$, integrating the cumulative mass bound against the exponential now yields
$$
 \left|F_\Omega-(1-2r/z)\right|\le\frac{2\sqrt2\,r}{\rho k^2}
 \le\frac{4\sqrt2\,r^2}{k^2}.
$$
In particular $|F_B|\ge 1-2/k$ for sufficiently large $k$. Uniformly for $1\le r\le100$,
$$
                  |F_\Omega|=1-\sqrt2\,r/k+O(k^{-2}).
$$

For $1+d_0\le r\le100$, subtract the last estimate from the disk estimate. Once $k$ is sufficiently large depending only on $d_0$, $|F_B|-|F_\Omega|\ge d/(\sqrt2 k)$. For $r\ge100$ and $k\ge100$, (17) and the disk lower bound give a positive absolute multiple of $\min(1,r/k)$, since $1/(8e)>2/100$. As $|F_B|\le1$, a positive modulus difference is a lower bound for $G_\Omega$. Combine these bounds with §6 for $d\le d_0$ to conclude Theorem 2. In this last region at high frequency only the analytic part of (5) is needed.

### 8. Scope, checks and source

The results reduce any unresolved comparison to bounded frequencies and sections separated from the disk. Combining with the explicit exclusions of [1], a counterexample would have to satisfy $d_0<d<0.7$ and $11/4<\omega<\min(K^2,324/d^2)$ up to choices of the constants. The thresholds in the reduction are existential. In particular the estimates do not by themselves give a practical mesh size or a numerical upper frequency for an exhaustive search.

**Compactness of the residual problem.** If some section beats the disk, a largest squared response ratio is attained by a convex nondisk at finite positive frequency. Indeed take a maximizing sequence with ratio greater than one. By the exclusions just given, translate to the centroid and take subsequences converging in Hausdorff distance and in frequency. The fixed area and bounded perimeter ensure a full-dimensional limit of area $\pi$. The response is continuous under this convergence. To see this, enclose the varying domains in a fixed box, extend the solutions by zero and use the real part of the energy estimate to bound them in $H^1_0$ of the box. A weak limit vanishes outside the limiting closure. It restricts to $H^1_0$ of the limiting domain by convexity, as is seen by shrinking and mollifying. Every smooth compactly supported test in that domain belongs to all the varying test spaces eventually, by convergence of the support functions and positive clearance. Hence the limit solves the correct equation and the integrals converge. This proves the assertion. We have not determined the maximum in this remaining region.

The [integer certificate](verify_hessian.py) and [recorded output](verify_hessian-output.txt) cover the bounded part of (5). Run the script using Python 3.10 or later with assertions enabled. It tests full intervals using rational enclosures. A separate numerical check (ancillary file `check_shapes.py` omitted) uses the conformal maps
$$
 \zeta\mapsto\frac{\zeta+\epsilon\zeta^{m+1}}{\sqrt{1+(m+1)\epsilon^2}},
 \qquad |\epsilon|(m+1)^2<1 .
$$
These preserve area and give strictly convex images since the real part of $1+\zeta F''/F'$ is positive for these maps $F$. The first normal variation is $\cos(m\theta)$. Pullback preserves Dirichlet energy and weights the mass and right-hand side by $|F'|^2$. A Fourier and Jacobi polynomial discretization compares the normalized squared deficit divided by $\epsilon^2$ after two-amplitude extrapolation to $2\operatorname{Re}(A(D_m-D_1))$. This is a consistency test only. The large-frequency estimates and all perturbation arguments are analytic. This is an AI-assisted partial solution for review.

1. Xinglang Zhang and Zhiqing Cui, [Does a circular pipe maximize flow amplitude under harmonic pressure forcing among convex sections?](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605), Physics Commons PC-90962, [fixed manuscript](https://github.com/DelicateNorman/oscillatory-pipe-flow/blob/27eb01a073e0cf630e768f8ab5d37ce10a250b32/proof.tex). The formulation, earlier exclusion regions and distance identity used in §7 are theirs.

---

<a id="part-19"></a>

## 19. Explicit bounds for the remaining frequency window

Zongzheng Zhang, Tsinghua University  
A quantitative supplement to [the stability proof](proof.md) for [PC-90962](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605)

Let $\Omega$ be a bounded open convex section of area $\pi$, $B$ the
unit disk, $Q_\Omega$ the integral of the Dirichlet solution of
$(-\Delta+i\omega)u=1$, $k=\sqrt\omega$ and $d=P(\Omega)/(2\pi)-1$.
We give conservative values for two previously unspecified cutoffs.

**Theorem.** For a nondisk, $|Q_\Omega|<|Q_B|$ under any one of
$$
 \begin{array}{ll}
  d\le10^{-15} & \text{at every frequency},\\
  d\le4\cdot10^{-13} & k\ge128,\\
  \omega\ge 9.5\cdot10^{13} & \text{for every convex section}.
 \end{array}                                                    \tag{W1}
$$
Together with [the low-frequency estimate](mixedband.md),
[the perimeter comparison](contact.md) and
[the inverse-frequency bound](innerband.md), any unresolved nondisk must satisfy
$$
  17<\omega<9.5\cdot10^{13},\qquad
  10^{-15}<d<\min(0.04,0.225/k,38/\omega).
                                                                 \tag{W2}
$$
For $k\le28$ it must also have $\omega d>0.044$ and
$\omega\mu>0.18$ in the notation of [the resonance estimate](uniform.md).
For $k\ge128$ it must have $d>4\cdot10^{-13}$. This still leaves a large
window of frequencies and shapes.

### 1. Constants in the quadratic variation

We give a direct argument for $k\ge28$. Use $s=i k^2$, $z=e^{i\pi/4}k$,
$v_j(\rho)=I_j(z\rho)/I_j(z)$, $D_j=v_j'(1)$,
$A=(D_2+2)/(D_1+1)$ and $w_m=m^2/(k+m)$. For $m\ge2$,
$$
 c w_m\le\operatorname{Re}(A(D_m-D_1))
       \le |A(D_m-D_1)|\le 5 w_m,\quad
 c=\begin{cases}0.036&28\le k<128,\\0.20&k\ge128.\end{cases}       \tag{W3}
$$

Here are the constants in the argument of §3 of the stability proof.
With $t=-\log\rho$, $V_j(t)=v_j(e^{-t})$,
$\lambda_j=\sqrt{j^2+ik^2}$ in the first quadrant and
$E_j=e^{-\lambda_j t}$, the same Wronskian and energy bounds give
$$
 |D_j-\lambda_j|\le4,\qquad
 \|e^{-t}(V_j-E_j)\|_2\le2.4 k^{-3/2},\qquad j\ge1 .
$$
In fact $a_j=\operatorname{Re}\lambda_j\ge k/\sqrt2$, so
$\sqrt2 k/\sqrt{a_j(a_j^2-1)}\le2.4/\sqrt k$ already at $k\ge28$.
With norms in $dt$, (6) of that proof gives
$\|e^t V_m\|_2\le\sqrt3(2^{-1/4}+2.4/k)/\sqrt k\le1.61/\sqrt k$.
Also $\|e^t E_1\|_2\le0.87/\sqrt k$. Hence with
$\Lambda=\lambda_m+\lambda_1$, (9) gives
$$
 \left|\frac{D_m-D_1}{m^2-1}-\frac1\Lambda\right|
 \le 2.4(1.61+0.87)/k^2<6/k^2 .
$$
In particular taking $m=2$ improves the phase estimate to
$$
 |A-1|\le \frac{1+3(1/(\sqrt2 k)+6/k^2)}{k-5}
  \le\begin{cases}0.048& k\ge28,\\0.009& k\ge128.\end{cases}
$$

For $m\le1.4k$ we have
$\sqrt2 k\le|\Lambda|\le\min(2.49k,2.001k+m)$, since
$|\lambda_m|=(m^4+k^4)^{1/4}\le m+k$.
The relative error in replacing $A(D_m-D_1)$ by $(m^2-1)/\Lambda$
is at most $0.048+1.048\cdot2.49\cdot6/28<0.608$,
or below $0.13$ for $k\ge128$. Since $|\arg\Lambda|\le\pi/4$,
the lower constant can be taken to be
$0.75(1/\sqrt2-0.608)/2.001$ or $0.75(1/\sqrt2-0.13)/2.001$,
respectively. The absolute upper constant is at most
$1.608\cdot2.4/\sqrt2$.

For $m>1.4k$, use (7) of the stability proof and $|D_1|\le Lk$
with $L=1.145$ or $1.032$ respectively, by the bound on $D_1-\lambda_1$.
Then $\operatorname{Re}(D_m-D_1)\ge(1-L/1.4)m$ and
$|D_m-D_1|\le(1+1/(2\cdot1.4^2)+L/1.4)m\le2.08m$.
Subtracting $2.08|A-1|m$ in the real part proves (W3), since
$m/(1+1/1.4)\le w_m\le m$.

### 2. Centering and the slope

In what follows take $0<d\le4\cdot10^{-13}$. Write
$\gamma(t)=\sum c_j e^{ijt}$ for the positively oriented arclength
parametrization with speed $r=1+d$ on a period $2\pi$. Translate
to $c_0=0$ and rotate to $c_1\ge0$. Area and length give
$$
 \sum j|c_j|^2=1,\qquad \sum j^2|c_j|^2=r^2,\qquad
 \sum_{j\ne0,1}j^2|c_j|^2\le2(r^2-1)\le4.01d.
$$
The last inequality uses $j^2\le2j(j-1)$ on those indices.
In particular $|1-c_1|\le5d$. By Cauchy–Schwarz with
$\sum_{j\ne0,1}1/j^2=\pi^2/3-1$ we have
$\sup|\gamma(t)-e^{it}|\le4\sqrt d$. The section lies between
the centered disks of radii $1\pm4\sqrt d$ by the support inequalities.

Let $\alpha(t)$ be a nondecreasing lift of the exterior normal angle,
so $\gamma'=ri e^{i\alpha}$ almost everywhere. Every supporting
normal at $\gamma(t)$ makes angle less than $0.01$ with $e^{it}$,
since its dot product with $e^{it}$ is at least $1-8\sqrt d$.
We may take $|\alpha-t|<0.01$ throughout, as the entire normal cone
obeys that bound modulo $2\pi$ and the lift traverses each jump
along this cone. Parseval gives
$$
 \left\langle|e^{i\alpha}-e^{it}|^2\right\rangle
        =2(1-c_1/r)\le5d .
$$
Here $1-(c_1/r)^2\le4.01d$ from the last sum.
A positive deviation $b=\alpha(t)-t$ persists forward at least
as $b-u$ for $0\le u\le b$. A negative deviation has the analogous
backward bound. Thus $10\pi d\ge0.99|b|^3/3$ and
$|\alpha(t)-t|\le5d^{1/3}$.

Choose a new origin $p$ minimizing $\int_\Omega\log|x-p|\,dx$ on
$|p|\le1/2$. Its gradient is $\int_\Omega(p-x)/|p-x|^2\,dx$,
equal to $\pi p$ for the disk by circular averaging. The difference
comes from an annulus of area $16\pi\sqrt d$ at distance at least
$0.49$ from $p$. This also justifies differentiating after subtracting
the disk integral. The gradient points outward on $|p|=1/2$, so
the minimum is interior and $|p|\le33\sqrt d$. The zero gradient
in polar coordinates about $p$ means the radial graph $1+f$ has
vanishing first harmonic. We have $|f|\le37\sqrt d$ and
$|\arg(\gamma(t)-p)-t|\le75\sqrt d$ modulo $2\pi$.
Thus $|f'|\le6d^{1/3}$ by multiplying the radius by the tangent
of the angle between radius and normal. The graph is Lipschitz
by convexity and the inner disk bound.

Write $f=g+b$, where $g$ has mean zero and $\sigma=\langle g^2\rangle$.
By area, $b=\sqrt{1-\sigma}-1$, $|b|\le\sigma\le37^2d$,
and $\|g\|_\infty\le74\sqrt d$.

### 3. A radial extension with explicit energy

Put $t=-\log\rho$ again. On the unit disk use the map
$$
 T(\rho,\theta)=\rho(1+h(t,\theta))e_\rho,\qquad
 h(t,\theta)=\tfrac12\int_{-1}^1 f(\theta+ty)\,dy .
$$
In the orthonormal polar frame,
$$
 M=D(T-\mathrm{Id})=
 \begin{pmatrix} h-h_t & h_\theta\\0 & h\end{pmatrix},\qquad
 |M|_{\rm F}\le\eta=8d^{1/3}<0.0006 .
$$
This Frobenius bound holds for $g$ as well, since
$|h_t|\le3d^{1/3}$, $|h_\theta|\le6d^{1/3}$ and
$74\sqrt d\le0.64d^{1/3}$. The map extends at zero by continuity,
is bi-Lipschitz by the derivative bound, and has the required image
by radial monotonicity.

Write $y_0=v_0$. We have $D_0=ik^2/(D_1+1)$, so $|D_0|\le1.22k$,
$|y_0|\le1$ and $|y'_0|=|D_0v_1|\le1.22k$ by subharmonicity.
Integration by parts gives
$$
 \int_0^1 (|y_0'|^2+k^2|y_0|^2)\rho\,d\rho
      =\operatorname{Re}D_0+\operatorname{Im}D_0<1.8k .
$$
Define
$$
 W_f^2=\int_B|M|_{\rm F}^2(|\nabla y_0|^2+k^2|y_0|^2),\qquad
 N=\sum_{|m|\ge2} w_{|m|}|g_m|^2 .
$$
Then
$$
 \frac{4\sigma}{k+2}\le N\le\frac{36d^{2/3}}{k},\qquad
 W_f^2=W_g^2+W_b^2\le27\pi k^2 N .                                \tag{W4}
$$
The first pair follows from the weights and the derivative bound.
For a unit Fourier coefficient with $n=|m|\ge2$, put
$S(x)=\sin(x)/x$. The squared Frobenius factor is
$$
 L_n(t)=|S(nt)-nS'(nt)|^2+(n^2+1)S(nt)^2\le2.25 n^2
$$
since $|S'|\le1/2$ by averaging exponentials. Also
$\int_0^\infty L_n\,dt=\pi/n+2\pi n/3+1\le3.4n$ by Parseval
for the uniform measure on $[-1,1]$ and its first moment, and
integration of the cross term. Use either the integrated energy
or the pointwise bound $2.5k^2$ and $\rho\,d\rho=-e^{-2t}dt$.
The cost in $W_g^2/(\pi k^2)$ is at most
$2\min(4.05n^2/k,8.5n)\le26w_n$ per squared coefficient.
Orthogonality gives the sum. Finally $M_b=bI$, so
$W_b^2/(\pi k^2)\le7.2 b^2/k\le2\sigma N$. This proves (W4).

### 4. The cubic error and strict comparison

Use the bilinear energy of §5 of the stability proof, on functions
with trace one. In detail, with $J=\det(I+M)$ and
$P=J(I+M)^{-1}(I+M)^{-T}$ put
$$
 a_f(y,v)=\int_B(P\nabla y\cdot\nabla v+sJyv),\qquad
 \mathcal L_f=a_f(y_f,y_f),\qquad y_f=(1-su)\circ T.
$$
The solution is stationary under zero-trace variations and
$Q_\Omega=\pi/s-\mathcal L_f/s^2$. In two dimensions $J=1+\operatorname{tr}M+\det M$
and the adjugate formula gives
$$
 \begin{aligned}
 P_1&=(\operatorname{tr}M)I-M-M^T,\qquad P_2=MM^T-(\det M)I,\\
 P-I-P_1&=(P_2-(\det M)P_1)/J .
 \end{aligned}
$$
For $x=|M|_{\rm F}\le\eta$, the operator norms of $P_1,P_2$ are
at most $\sqrt2 x,1.5x^2$, respectively. Indeed $P_1$ is symmetric
traceless with squared eigenvalue $(M_{11}-M_{22})^2+(M_{12}+M_{21})^2$.
Using $|J-1|\le\sqrt2 x+x^2/2$ gives
$$
 \|P-I\|\le1.5x,\quad
 \|P-I-P_1\|\le1.6x^2,\quad
 \|P-I-P_1-P_2\|\le3\eta x^2 .
$$
The same bounds apply to the scalar $J$ and its homogeneous terms.

Use the energy norm $\|v\|_k^2=\int_B(|\nabla v|^2+k^2|v|^2)$.
On zero-trace functions denote the operators of the forms by
$T_f,T_0$, and their homogeneous form terms by $a_1,a_2$.
The inverse norm for $T_0$ is at most $\sqrt2$, by rotating the
form by $-\pi/4$ and using the conjugate test. Thus
$\|T_f^{-1}\|\le1.42$ since $\|T_f-T_0\|\le1.5\eta$.
Define $\ell=(a_f-a_0)(y_0,\cdot)$ and $\ell_1=a_1(y_0,\cdot)$.
Their dual norms are bounded by $1.5 W_f,\sqrt2 W_f$ and their
difference by $1.6\eta W_f$. Stationarity gives the exact formula
$\mathcal L_f=a_f(y_0,y_0)-\ell(T_f^{-1}\ell)$, whence
$$
 \mathcal L_f-\mathcal L_0=
 a_1(y_0,y_0)+a_2(y_0,y_0)-\ell_1(T_0^{-1}\ell_1)+R,\qquad
 |R|\le18\eta W_f^2 .                                              \tag{W5}
$$
Indeed the direct coefficient error costs $3\eta W_f^2$, replacing
both loads costs at most $3\cdot1.42\cdot1.6\eta W_f^2$, and
the inverse identity adds at most $2\cdot1.42^2\cdot1.5\eta W_f^2$.

Rotational invariance implies the linear term depends only on $b$
and there is no quadratic cross term between $g$ and $b$, by averaging
rotates of $g$. The quadratic value on $b$ is bounded by $5W_b^2$.
The linear functional on constants has norm at most $7.2\pi k$
by $P_1(bI)=0$ and the integrated disk energy. Replacing $b$ there
by $-\sigma/2$ costs at most $7.2\pi k\sigma^2$, since $2b+b^2=-\sigma$.
These retained terms give exactly the area-preserving quadratic
coefficient (4) in the stability proof. To see this first apply
(W5) along $\tau g+\sqrt{1-\tau^2\sigma}-1$ for fixed trigonometric
polynomials and identify the second coefficient as $\tau\to0$.
Here the expansion uses only smallness of $M$, with its actual norm
bound in place of $\eta$. Pass to general $g$ by Fourier approximation
in $H^1$, since (W4) bounds the quadratic forms continuously in that
norm and (W3) controls the series.

By the disk identity in (3),
$k^4|Q_B|\ge\pi k^2(1-2|D_0|/k^2)\ge0.91\pi k^2$.
Consequently
$$
 \frac{Q_\Omega}{Q_B}=1-2\sum_{|m|\ge2}
       A(D_{|m|}-D_1)|g_m|^2+R',\qquad |R'|\le600\eta N .           \tag{W6}
$$
Indeed after division by $\pi k^2$ the three error bounds above
sum to at most $(486\eta+12\sigma)N$, and $\sigma\le\eta$.

For $28\le k<128$ use $d\le10^{-15}$, hence $600\eta\le0.048$.
For $k\ge128$ use $d\le4\cdot10^{-13}$, hence $600\eta<0.36$.
Thus in both cases $Z=1-Q_\Omega/Q_B$ satisfies
$\operatorname{Re}Z\ge0.024N$ and $|Z|\le11N$. Since $0<N<10^{-8}$
by (W4) for a nondisk in these ranges,
$1-|1-Z|^2\ge(0.048-121 N)N>0$.

For $k\le28$ the first line of (W1) follows from (U7) of the
resonance estimate. For $\omega\ge9.5\cdot10^{13}$ we have $k\ge128$
and either $d\le4\cdot10^{-13}$ or $\omega d>38$, where (IB1)
applies. This proves the last line and completes (W1).

---

<a id="part-20"></a>

## 20. A finite condition on the lowest modes of a possible maximizer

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

### 1. Removing the loss for intermediate values of $k$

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

### 2. Allowing all the low coefficients to be nonzero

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

### 3. The low coefficients of the rotation speed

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

---

<a id="part-21"></a>

## 21. A shear estimate on the logarithmic cylinder

Zongzheng Zhang, Tsinghua University  
Further research on [PC-90962](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605)

For a bounded open convex section $\Omega$ of area $\pi$, write
$B$ for the unit disk, $P(\Omega)$ for perimeter, and
$Q_\Omega=\int_\Omega u$, where $(-\Delta+i\omega)u=1$ with
zero Dirichlet data. Set $k=\sqrt\omega$ and $d=P(\Omega)/(2\pi)-1$.

**Theorem.** Every nondisk satisfies $|Q_\Omega|<|Q_B|$ under
any one of the following conditions.
$$
 \begin{array}{ll}
 d\le0.00004 &\text{at every frequency},\\
 \omega\ge950000 &\text{for every convex section},\\
 k\ge28 &\text{under the graph condition (Cyl1) below}.
 \end{array}
$$
The graph condition requires an origin about which the radial function
is $e^{h(\theta)}$ and
$$
 h_1=h_{-1}=0,\qquad
 \|h\|_\infty\le0.012,\qquad \|h'\|_\infty\le0.12 .                \tag{Cyl1}
$$
Here $h_m=\langle h e^{-im\theta}\rangle$ with angular average
$\langle\cdot\rangle$. Section 6 proves the conversion from perimeter.
The graph test itself only needs a star-shaped Lipschitz graph of
area $\pi$ satisfying (Cyl1).

The change of variables needs **no radial smoothing**.
In the trial energy one angular derivative cancels exactly. Bounding
the two terms in that cancellation separately would introduce
a full angular derivative at arbitrarily high modes. We retain the
linearized response and estimate the residual it leaves.

### 1. Bounds for the disk solutions

Use $k\ge28$, $s=ik^2$, $z=e^{i\pi/4}k$, $t=-\log\rho$ and
$$
 V_n(t)=I_n(z e^{-t})/I_n(z),\quad D_n=-V_n'(0),\quad
 A=\frac{D_2+2}{D_1+1}=\frac{\pi D_0^2}{s^2 Q_B}.
$$
Here $n$ is a nonnegative integer. These are the modes of
[the disk stability proof](proof.md), with differential equation
$-V_n''+(n^2+s e^{-2t})V_n=0$. Write
$$
 R_n=\operatorname{Re}D_n,\qquad
 I_n^*=\int_0^\infty e^{-2t}|V_n|^2dt=\operatorname{Im}D_n/k^2,
 \qquad S_n=\int_0^\infty|V_n|^2dt\quad(n\ge1).
$$
We will use
$$
 \begin{gathered}
 |A-1|\le0.048,\quad 0.98k\le |D_0|\le1.01k,\quad k I_0^*\le0.72,\\
 0.687\le R_1/k\le0.708,\qquad k I_1^*\le0.71,\quad k S_1\le0.76,\\
 k I_n^*\le0.77,\qquad k S_n\le0.83\quad(n\ge2).
 \end{gathered}                                                 \tag{Cyl2}
$$
Use the phase estimate in [the explicit window proof](explicitwindow.md)
and $|D_0-z+1/2|\le0.225/k$ in [the perimeter estimate](innerband.md).
By $D_1=s/D_0-1$ we have
$$
 |D_1-z+1/2|\le
 (1/4+0.225(k+1/2)/k)/(k-1/2-0.225/k)<0.5/k.
$$
For $n\ge1$ put $\lambda_n=\sqrt{n^2+ik^2}$ in the first quadrant,
$a_n=\operatorname{Re}\lambda_n$. Improve the bound
$|D_n-\lambda_n|\le4$ in §3 of the disk stability proof by applying
Cauchy–Schwarz to the very same Wronskian, retaining $V_n$.
$$
 |D_n-\lambda_n|\le
 k^2\sqrt{\frac{I_n^*}{a_n(a_n^2-1)}}\le1.56 .
$$
Indeed $k I_n^*\le1/\sqrt2+4/k$ initially and $a_n\ge k/\sqrt2$.
This proves the stated $I_n^*$ estimates.

For the remaining estimates, use the positive series from §3
of the disk stability proof, writing $|V_n|^2=\sum_j c_j e^{-2\alpha_j t}$
where $\sum c_j=1$, $c_j\ge0$, $\alpha_j=n+2j$.
Then $S_n\ge1/(2R_n)$ by Jensen, since
$\sum c_j\alpha_j=R_n$. Also
$\sum c_j\alpha_j^2=(n^2+|D_n|^2)/2$ by the equation at zero.
By the successive coefficient ratio there,
$$
 \begin{aligned}
 S_n-I_n^*&=\sum_{j\ge0}\frac{c_j}{2\alpha_j(\alpha_j+1)}\\
 &\le\frac{2}{k^4}\sum_{j\ge1} c_j\frac{\alpha_j^3}{\alpha_j-2}
 \le\frac{2}{k^4}\left(\frac{n^2+|D_n|^2}{2}+2R_n+12\right).
 \end{aligned}
$$
In fact the multiplier after shifting one index is
$2(\alpha_j^2-n^2)\alpha_j/(k^4(\alpha_j-2))$.
For $n=1$ substitute $|D_1|\le1.02k$ and $R_1\le0.708k$.
For $2\le n\le0.61k$ use $|D_n|\le1.09k$ by the improved Wronskian
and $k I_n^*\le1/\sqrt2+1.56/k$. Above $0.61k$ simply use
$S_n\le1/(2n)$. This proves (Cyl2).

### 2. A projected coefficient for each mode

Set $b_n=\operatorname{Re}((A/|A|)(D_n-D_1))$.
We claim, for all $n\ge2$,
$$
 b_n\ge\begin{cases}
 0.26(n^2-1)/k & n\le1.05k,\\
 0.998n-0.745k & n\ge1.05k .
 \end{cases}                                                     \tag{Cyl3}
$$
For the second bound use $|\sin(\arg A)|\le0.048$ by (Cyl2),
$R_n\ge n$, and $|\operatorname{Im}(D_n-D_1)|\le0.77k$.
For the first bound when $k\ge128$, use §1 of the explicit window
proof, including $|A-1|\le0.009$ and
$$
 \left|\frac{D_n-D_1}{n^2-1}-\frac1{\lambda_n+\lambda_1}\right|
 \le6/k^2 .
$$
Here $|\lambda_n+\lambda_1|/k\le2.223$ by the restriction on $n$.
The coefficient $(1/\sqrt2-0.009-1.009\cdot2.223\cdot6/128)/
(2.223\cdot1.009)$ exceeds 0.26.

For $28\le k\le128$ run [the verifier](verify_cylinder.py) with
[the disk recurrence](verify_hessian.py) and Python 3.10 or later.

    python -I -B verify_cylinder.py

Use exactly the proof of §1 of [the finite coefficient test](bridge.md)
for the lower numerator of $\operatorname{Re}(A(D_n-D_1))$.
On $i/4\le k^2\le(i+1)/4$ test through $n=135$, skipping a mode
only if $1600n^2>441(i+1)$. The new test is that this real part
exceeds $0.273(n^2-1)/k_0$ with
$k_0=\lfloor\sqrt{2500i}\rfloor/100$. It uses only integer
multiplication after clearing denominators. Since $k_0\le k$,
$0.273/1.048>0.26$ and $135>1.05\cdot128$, this completes (Cyl3).
The [recorded run](verify_cylinder-output.txt) covers all 62,400 cells.

Two consequences for $n\ge2$ are
$$
 \frac{0.78}{k}\le b_n,\qquad
 |D_n-D_1|\le\min(4b_n,0.8n^2/k).                                \tag{Cyl4}
$$
Indeed the Wronskian gives $|D_n-D_1|\le(n^2-1)\sqrt{S_n S_1}$,
and $\sqrt{0.83\cdot0.76}<0.8$. For $n\ge1.05k$ use also
$|D_n-D_1|\le (b_n+0.048\cdot0.77k)/0.998+0.77k$
and $b_n\ge0.3029 k$.

### 3. Estimating the first response

Use the norm in $dt$ on $0<t<\infty$. Let $P=e^{-t}V_1=-V_0'/D_0$
and $W_n=P-V_n$. We prove for $n\ge2$
$$
 n\|V_n\|\le2.08\sqrt{b_n},\quad
 \|W_n'\|\le1.14\sqrt{b_n},\quad
 k\|e^{-t}W_n\|\le1.79\sqrt{b_n}.                                 \tag{Cyl5}
$$
The first estimate follows from (Cyl2)–(Cyl3) for $n\le1.05k$,
and $n^2S_n\le n/2$ above that threshold.

Split $W_n$ as $P-V_1$ plus $D=V_1-V_n$. For $\chi=1-e^{-t}$,
test the equation for $V_1$ against $\chi^2\overline{V_1}$. Taking
real and imaginary parts gives
$$
 \|(\chi V_1)'\|^2+\|\chi V_1\|^2=I_1^*,\qquad
 k^2\|e^{-t}\chi V_1\|^2\le2\sqrt{I_1^*}\|(\chi V_1)'\|\le2I_1^*.
$$
The imaginary estimate uses that adding $\chi' V_1$ to $\chi V_1'$
in the mixed product does not change its imaginary part.

Write $L_j=-\partial_t^2+j^2+s e^{-2t}$. Since
$L_1D=(n^2-1)V_n$ and $L_n D=(n^2-1)V_1$, the average equation
tested against $\bar D$ gives
$$
 \begin{aligned}
 \|D'\|^2+\tfrac12(n^2+1)\|D\|^2
    &=\tfrac12(n^2-1)(S_1-S_n),\\
 k^2\|e^{-t}D\|^2&\le(n^2-1)\sqrt{S_1(S_1-S_n)} .
 \end{aligned}                                                  \tag{Cyl6}
$$
In the second line use either equation's imaginary part and
$\|D\|^2\le S_1-S_n$. Alternatively put $X=k\|e^{-t}D\|$.
By (6) of the disk stability proof
$\|e^t V_n\|^2\le3 I_n^*$. Testing $L_1D$ gives
$$
 \|D'\|^4+X^4\le M^2 X^2,\qquad
 M=1.53(n^2-1)k^{-3/2}.
$$
Thus $\|D'\|\le M/\sqrt2$ and $X\le M$.

Here are explicit checks of the constants after the triangle inequality.
Put $x=n/k$ and $r_n=R_n/k$. By §1,
$r_n\le\sqrt{(x^2+\sqrt{x^4+1})/2}+0.056$.
For $x\le1.05$ the upper bounds for
$\|W_n'\|/\sqrt{b_n}$ and $k\|e^{-t}W_n\|/\sqrt{b_n}$
are obtained by adding respectively
$$
 \frac{(\sqrt{0.71},\sqrt{1.42})}{\sqrt{0.26(n^2-1)}}
$$
to either of the following pairs, where $H=0.76-1/(2r_n)$:
$$
  \frac{1.53x}{\sqrt{0.26}}(1/\sqrt2,1),\qquad
  \frac1{\sqrt{0.26}}(\sqrt{H/2},(0.76H)^{1/4}).
$$
Use the first pair for $2\le n\le4$, bounding $x\le n/28$ for
each index separately. Use the second for $5\le n\le14$ with
$r_n\le0.86$ and for $n\ge15$ with $r_n\le1.20$.

For $1.05\le x\le2.4$ use $r_n\le2.47$ and
$n/\sqrt{k b_n}\le1.92$ by checking $x^2/(0.998x-0.745)$
at both ends. Thus it suffices to add
$(\sqrt{0.71},\sqrt{1.42})/(28\sqrt{0.3029})$
to $1.92(\sqrt{H/2},(0.76H)^{1/4})$.

For $x\ge2.4$, $r_n\le x+0.07$ by
$\sqrt{(x^2+\sqrt{x^4+1})/2}\le x+1/(8x^3)$.
Therefore $\|V_n'\|^2/k=r_n-n^2 S_n/k\le x/2+0.105$ by Jensen.
Integration by parts against $V_1''$ gives
$$
  \|D'\|^2/k\le x/2+0.105-0.687+2.01/x .
$$
Indeed $\int V_1'\overline{V_n'}=D_1-\int(1+s e^{-2t})V_1\overline{V_n}$,
the last integral has modulus at most $(1+k^2)/(n+1)$ by the
positive series, and $\|V_1'\|^2\le R_1$. The displayed upper
bound is less than $0.9(0.998x-0.745)$ by subtraction at 2.4 and
monotonicity of the difference. For the other estimate use simply
$X\le(\sqrt{0.71}+\sqrt{0.77})\sqrt k$. Adding the same first
pair as for $1.05\le x\le2.4$ to the normalized bounds proves (Cyl5).

For $n=0$, $W_0$ has zero trace and $L_0W_0=2P'$ with
$P'=-s e^{-2t}V_0/D_0$. Testing against $\overline{W_0}$ as
in the estimate with $M$ gives
$$
 \max(\|W_0'\|,k\|e^{-t}W_0\|)\le 2k\sqrt{I_0^*}/|D_0|
                                \le 1.74/\sqrt k .              \tag{Cyl7}
$$
Also $|D_0-D_1|\le0.725/k$ by the bounds in §1.

### 4. A stationary trial in sheared coordinates

Write the physical radius as $\exp(h(\theta)-t)$. This is a radial
bi-Lipschitz deformation of the disk, fixing the origin.
Integrate in $dt\,d\theta/(2\pi)$ below and put $j=e^{2h}$.
The pulled-back bilinear energy divided by $2\pi$ is
$$
 a_h(y,v)=\int\left[y_t v_t+(y_\theta+h'y_t)(v_\theta+h'v_t)
                     +s e^{-2t} j yv\right].
$$
Use the zero-trace energy norm
$\|v\|_E^2=\int(|v_t|^2+|v_\theta|^2+k^2 e^{-2t}|v|^2)$.
These spaces are the disk Sobolev spaces in polar coordinates.
The stationary function $y_h$ is the pullback of $1-su$, with
trace one at $t=0$. Testing against $y_h-1$ gives
$$
 \mathcal L_h=a_h(y_h,y_h),\qquad
 Q_\Omega=\pi/s-2\pi\mathcal L_h/s^2 .
$$
Set $y_0=V_0$ and use the zero-trace first response
$$
 w=D_0\sum_{m\in\mathbb Z}W_{|m|}(t)h_m e^{im\theta}.
$$
Then for zero-trace tests,
$$
 a_0(w,v)=-\int (h' y_0' v_\theta+2s e^{-2t}h y_0 v).
$$
This follows by $L_n W_n=2P'+n^2P$, $D_0P=-y_0'$.
For general Lipschitz $h$ this calculation follows by $H^1$
Fourier approximation and bounded inversion. Crucially the angular
term in the gradient of the trial $y_0+w$ is $B+h'w_t$, with
$$
 B=w_\theta+h'y_0'=-D_0\sum_m im V_{|m|}(t)h_m e^{im\theta}.
$$
The part containing $P h'$ cancels, even when the Fourier support
is unbounded.

Write $\mathcal B=\sum_{|m|\ge2}b_{|m|}|h_m|^2$ and
$T=|D_0|\sqrt{\mathcal B}$. This is positive for a nondisk in (Cyl1).
Area gives $\langle j\rangle=1$, so Taylor's theorem implies
$$
 |h_0|\le e^{0.024}\langle h^2\rangle,\qquad
 |h_0|^2\le0.00016\sum_{|m|\ge2}|h_m|^2
            \le0.00021 k\mathcal B .
$$
The second estimate uses $\langle h^2\rangle\le0.012^2$
and the absence of the first harmonic. By orthogonality,
(Cyl2), (Cyl4), (Cyl5) and (Cyl7) give, with the just specified
normalized integral,
$$
 \begin{gathered}
 \|B\|_2\le2.10T,\quad \|w_t\|_2\le1.15T,\quad
 \|k e^{-t}w\|_2\le1.80T,\qquad
 \|k e^{-t}h y_0\|_2\le1.04T .
 \end{gathered}                                                 \tag{Cyl8}
$$
For the last bound the squared ratio is at most
$0.72(1/0.78+0.00021)/0.98^2$. In the middle two bounds the
constant mode costs at most $1.74^2\cdot0.00021$ in the squared ratio.

### 5. The quadratic term and the exact residual

In $a_h(y_0+w,y_0+w)-\mathcal L_0$ the term in $(j-1)y_0^2$
integrates to zero by area, and $a_0(y_0,w)=0$. The remaining
quadratic expression is
$$
 \mathcal Q=\int\left[w_t^2+B^2+s e^{-2t}(w^2+4h y_0 w)\right]
          =D_0^2\sum_m(D_{|m|}-D_1)|h_m|^2.                     \tag{Cyl9}
$$
To check the last equality, a single absolute mode $n$ after division
by $D_0^2$ has coefficient
$$
 \int_0^\infty\left[(P'-V_n')^2+n^2 V_n^2+
       s e^{-2t}(P-V_n)^2-4P'(P-V_n)\right]dt .
$$
The pure $V_n$ energy is $D_n$. The cross gradient and mass integral
$\int(P' V_n'+s e^{-2t}P V_n)$ equals $-P'(0)+2\int P'V_n$
since $L_0 P=2P'$. The same identity with $V_n$ replaced by $P$
gives the pure $P$ energy. Substitution, using $\int P'P=-1/2$
and $P'(0)=-1-D_1$, gives $D_n-D_1$. This calculation also includes
the constant mode. All products here are bilinear.

Write $\delta=0.12$ and $H=0.012$. The remaining trial terms are
$$
 \int \left[
   2h'B w_t+(h')^2 w_t^2+
   s e^{-2t}\left((j-1)w^2+2(j-1-2h)y_0w\right)\right].
$$
Their modulus, divided by $T^2$, is at most
$$
 \begin{aligned}
 &2\delta\cdot2.10\cdot1.15+\delta^2\cdot1.15^2\\
 &\quad +2H e^{2H}(1.80^2+2\cdot1.04\cdot1.80)<0.771 ,
 \end{aligned}
$$
by (Cyl8) and $|j-1-2h|\le2He^{2H}|h|$.

The residual $\ell(v)=a_h(y_0+w,v)$ for zero-trace $v$ equals
$$
 \int\left[
 h'(B+h'w_t)v_t+h'w_t v_\theta+
 s e^{-2t}\left((j-1)w+(j-1-2h)y_0\right)v\right] .
$$
This follows by subtracting the first response equation. Thus
$$
 \|\ell\|_{E^*}^2/T^2
 \le\delta^2\left((2.10+1.15\delta)^2+1.15^2\right)
       +\left(2H e^{2H}(1.80+1.04)\right)^2 .
$$
For $e=y_h-y_0-w$ stationarity gives $a_h(e,v)=-\ell(v)$, and
the correction from trial to stationary energy is $-a_h(e,e)$.
Coercivity follows by taking the real part after multiplying the
conjugate-test identity by $e^{-i\pi/4}$. The gradient part of
the unrotated form is bounded below by $1-\delta$ times the
undeformed gradient energy, since the mixed term costs at most
$\delta$ times that energy. Also $j\ge e^{-2H}\ge1-\delta$.
Hence
$$
 |a_h(e,e)|/T^2\le\frac{\sqrt2}{1-\delta}\|\ell\|_{E^*}^2/T^2
                    <0.155 .
$$
The total error relative to (Cyl9) is below $0.926 T^2$.

Let $Z=1-Q_\Omega/Q_B$. Dividing by $2|A|$ gives
$$
 \frac{Z}{2|A|}=\frac{A}{|A|}
        \sum_m(D_{|m|}-D_1)|h_m|^2+\mathcal R,\qquad
 |\mathcal R|\le0.926\mathcal B .
$$
By (Cyl7) and the bound on $h_0$, the absolute constant mode cost
is below $0.001\mathcal B$. By (Cyl4),
$\operatorname{Re} Z\ge 2|A|\cdot0.073\mathcal B$,
$|Z|\le2|A|\cdot5\mathcal B$ and
$\mathcal B\le0.8\delta^2/k$. Since
$25\cdot1.048\cdot0.8\delta^2/28<0.073$, we have
$2\operatorname{Re}Z>|Z|^2$. This proves the graph test.

### 6. A center and a slope bound from perimeter

Suppose $0<d\le0.00004$. Use the Steiner point as initial center,
so the support function $H=r+\eta$, $r=1+d$, has no first harmonics.
Let $D=r^2-1$. The support-function identities of §2 of the perimeter
estimate give
$$
 \sum_{|n|\ge2}(n^2-1)|\eta_n|^2=D,\qquad
 \|\eta\|_\infty\le\sqrt{3D/2},\qquad
 1-\epsilon\le H\le1+\epsilon,\quad
 \epsilon=d+\sqrt{3D/2}\le0.011 .
$$
For general convex sections these follow by smooth circular
convolution, preserving $H''+H\ge0$ in distributions, and by
area continuity and $H^1$ convergence.

First we show $\|H'\|_\infty\le0.116$. At a differentiability
point with $H'=v>0$ the derivative at forward distance $t$
is at least $v-Mt$ almost everywhere, with $M=1.011$, by the
distributional bound on $H''$. Use the reverse direction for a
negative value. We have $v\le M$ since the section lies in $MB$.
With $\phi=(v-Mt)_+$ on $0\le t<2\pi$ and the starting point
as angular origin, write $Y=\langle\phi^2\rangle=v^3/(6\pi M)$.
Then
$$
 Y^2\le\langle H'\phi\rangle^2
 \le D\sum_{|n|\ge2}\frac{n^2|\phi_n|^2}{n^2-1}
 \le D(Y+\tfrac12\langle\phi\rangle^2).
$$
For the last inequality use Parseval, $|\phi_n|\le\langle\phi\rangle$
and $\sum_{|n|\ge2}(n^2-1)^{-1}=3/2$.
Thus $v^3\le6\pi M D(1+3v/(16\pi M))$ by
$\langle\phi\rangle=v^2/(4\pi M)$. Substituting first $v\le M$
and then $v\le0.12$ gives $v\le0.116$.

We now change center to kill the first harmonic of the **logarithm**
of the radial function. At the Steiner point denote the radial
function by $R$. We have $1-\epsilon\le R\le1+\epsilon$, $R\le H$
in each direction, and $\langle R-1\rangle=-\langle(R-1)^2\rangle/2$
by area. Consequently
$$
 |\langle e^{i\theta}\log R\rangle|
 \le \langle H-R\rangle+
          \frac{\epsilon^2}{2(1-\epsilon)^2}
 \le d+\frac{\epsilon^2}2+\frac{\epsilon^2}{2(1-\epsilon)^2}
 \le4.2d .
$$
Use $\epsilon^2\le3.03d$. For a center $p$ near zero let $R_p$
be its radial function and define $U(p)=\int_\Omega |x-p|^{-1}dx$.
Then
$$
      \nabla U(p)=\int_0^{2\pi} e^{i\theta}\log R_p(\theta)\,d\theta
$$
in planar vector notation. Indeed, subtract a fixed disk centered
at the point of differentiation and contained in the section.
That disk's potential is differentiable there with zero gradient,
as follows by integrating its radial function for nearby centers.
The remaining integral can be differentiated directly, giving the
formula.

For $|p|\le10d$ subtract instead the potential of the original
unit disk. The difference of gradient fields is Lipschitz there
with constant at most $8\pi\epsilon/(1-\epsilon-10d)^3<0.10\pi$,
by differentiating on the annulus and using the operator norm
$2/|x-p|^3$ of the Hessian. For the unit disk,
$\log R_p=\tfrac12\log(1-|p|^2)-
\operatorname{arsinh}(p\cdot e^{i\theta}/\sqrt{1-|p|^2})$.
The disk gradient points toward zero with magnitude at least
$\pi |p|$, since the derivative of the latter inverse hyperbolic
sine with respect to $p\cdot e^{i\theta}$ at fixed $|p|$ is at
least one. On $|p|=10d$ the full gradient points inward as
$8.4d+0.10\cdot10d<10d$. An interior maximum therefore gives
the desired center.

For this center the radius is within $\epsilon+10d$ of one, so
$\|\log R_p\|_\infty\le0.012$. In each supporting direction the
tangential component of a contact point relative to the original
center lies between the one-sided support derivatives. This follows
by taking difference quotients in the support inequality, and
also bounds the component at any point of a flat side. Consequently
the tangent of the angle between the new radius and any supporting
normal is bounded in absolute value by
$$
              \frac{0.116+10d}{1-\epsilon-10d}<0.12 .
$$
At differentiability points this is the absolute logarithmic radial
slope. The radial function is Lipschitz by the inner disk bound
and convexity. Thus (Cyl1) holds.

For $k\le28$ and $d\le0.00004$ use $\omega d\le0.03136<0.05$
and the perimeter consequence of (G5) in
[the resonance estimate](gapbounds.md). Finally if $\omega\ge950000$
and $d>0.00004$, then $\omega d>38$ and (IB1) applies.
This proves both remaining assertions.

---

<a id="part-22"></a>

## 22. Splitting the slope products by angular frequency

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

### 1. Disk estimates at the new cutoffs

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

### 2. Approximating two modes together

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

### 3. An estimate for arbitrary mixtures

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

### 4. Perimeter, symmetry and the global cutoff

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

### 5. Reproduction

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

---

<a id="part-23"></a>

## 23. Two-time heat inequalities and a smaller frequency window

Zongzheng Zhang, Tsinghua University  
Research supplement for [PC-90962](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605)

For a bounded open convex planar section $\Omega$ of area $\pi$, let $Q_\Omega$ be the integral of the solution to $(-\Delta+i\omega)u=1$ with zero trace. Write $B$ for the unit disk, $k=\sqrt\omega$ and $r=P(\Omega)/(2\pi)=1+d$.

**Theorem.** For every nondisk, $|Q_\Omega|<|Q_B|$ under either condition
$$
                   \omega d\ge1.365,\qquad \omega\ge4500.          \tag{OT1}
$$
In particular the following thresholds $D$ on $\omega d$ suffice for the indicated closed bands.
$$
\begin{array}{c|cccc}
 k &[7.5,13]&[13,40]&[40,55]&[55,67.5]\\ \hline
 D &1.35&1.1&1.3&1.125
\end{array}                                                       \tag{OT2}
$$
The proof uses a two-time consequence of the convexity of the derivative of an erosion area before extinction. It bounds the error from extinction using a finite set of directions for the centered Brownian path. The result leaves some intermediate frequencies and small positive perimeter deficits open.

### 1. Two-time inequalities

Use the spectral probability measure in [the heat note](heat_extra.md). Its weights are the squared integrals of real orthonormal Dirichlet eigenfunctions divided by $\pi$. For $y=\lambda/k^2$ set
$$
 F=i k^2 Q_\Omega/\pi=\mathbb E\frac{1+iy}{1+y^2},
 \qquad Y(p)=\mathbb E e^{-p^2 y}.
$$
For any $p>0$ set $u_p=p^2y$, $L_p=e^{-u_p}$, $z_p=rp/k$. Given an upper bound $r\le R$, put
$$
 \rho_*=R-\sqrt{R^2-1},\qquad
 b_p=(0.95\rho_* k/p)^2,\qquad
 E_p=12\,\frac{Rp}{k}(1+b_p)e^{-b_p}.
$$
We claim, for $0<a<p$,
$$
 \begin{aligned}
 \mathbb E[-2u_p^2 L_p]&\le -1.12837915 z_p+E_p,\\
 \mathbb E\left[\frac{p}{a}u_a L_a-\frac{a}{p}u_p L_p
                  -2(1-a/p)u_p^2 L_p\right]&\le E_p .
 \end{aligned}                                                     \tag{OT3}
$$

Take a Brownian path of generator $\Delta$ run to time one, with convex hull $K$. With $D=\overline\Omega$ define
$$
 g(p)=|D\ominus(p/k)K|/\pi,\qquad M=V(D,K)/\pi ,
$$
where $V$ denotes mixed area. As in [Sections 2–3 of the heat note](heat_extra.md), $Y(p)=\mathbf E g(p)$ under path expectation, $\mathbf E M=2r/\sqrt\pi$ and $g'(0+)=-2M/k$. Each $g$ is decreasing and convex, equal to zero after extinction at a random parameter $\tau$. Its derivative **before extinction** is convex. Indeed there $g'(p)=-2V(D\ominus(p/k)K,K)/(\pi k)$, and the mixed area is concave by inclusion, monotonicity and Minkowski interpolation.

Fix $a\ge0$. In distributions on $p>a$ we therefore have
$$
 g'(p)-g'(a+)-(p-a)g''(p)\le (2M/k){\bf1}_{\{\tau\le p\}} .
$$
Before extinction the tangent inequality for $g'$ gives a nonpositive left side. After extinction $-g'(a+)\le2M/k$. Any atom of $g''$ at extinction has the favorable sign. The uniform pathwise derivative bound $2M/k$ is integrable, so averaging also gives the prescribed right derivative at $a=0$.

To control the right side, let $X_s$ be the path and put $Z=\max_{0\le s\le1}|X_s-X_1/2|$. We have $M\le rZ$ by translation invariance and monotonicity of mixed area. The section contains a disk of radius $\rho_*$ by integrating the inner perimeter bound $P(l)\le 2\pi(r-l)$ as in [the exit estimate](tail.md). Thus $\tau\le p$ implies $Z\ge\rho_* k/p$.

Take ten equally spaced directions and let $W_j$ be the maximum projection in direction $j$ of the centered path $X_s-X_1/2$. At least one satisfies $W_j\ge0.95 Z$ since $\cos(\pi/10)>0.95$. By the reflection calculation in [Section 3 of the heat note](heat_extra.md), each $W_j$ has density $4w^2 e^{-w^2}/\sqrt\pi$ for $w>0$. Consequently
$$
 \frac pk\mathbf E[M{\bf1}_{\{\tau\le p\}}]
 \le \frac{Rp}{0.95k}\sum_{j=1}^{10}
      \mathbf E[W_j{\bf1}_{\{W_j\ge\sqrt{b_p}\}}]
 =\frac{20Rp}{0.95\sqrt\pi\,k}(1+b_p)e^{-b_p}
 \le E_p .
$$
Multiplying the averaged distributional inequality by $p/2$ now gives a pointwise upper bound $E_p$ for
$$
          \frac p2\{Y'(p)-Y'(a+)-(p-a)Y''(p)\},
$$
since both sides are continuous for $p>a$. For $a>0$ differentiate the spectral representation to get the second line of (OT3). For $a=0$ use $Y'(0+)=-4r/(k\sqrt\pi)$ from the path formula, giving the first line. This avoids differentiating individual spectral terms at zero.

### 2. What is certified

We use three lists of scalar rows in this order.

| List | Range of $k$ | Bound used for $R$ on a band with left endpoint $l$ |
|---|---|---|
| [First](outer3.json) | $[7.5,78]$ | $1+0.225/l$ |
| [Second](outer3_high.json) | $[55,78]$ | $1+1.5/l^2$ |
| [Third](outer3_join.json) | $[78,90]$ | $1+2/l^2$ |

The first restriction follows from (IB1) of [the inverse-frequency estimate](innerband.md). The second is available because the first list already proves comparison for $\omega d\ge1.5$ throughout $[55,78]$. The third follows independently from the $K=64$ row of [the two-point estimate](outer2.md). In all cases we can omit sections already proved strictly inferior.

Each band is a list $[a,b,D,\text{rows}]$, with the two endpoints of $k$ and the sufficient threshold $D$ on $\omega d$ stored in thousandths. The rows on each band cover the whole closed interval $[-2.829,2.829]$ for $v$ in
$$
             \operatorname{Im} F=\sqrt2 t+v t^2,\qquad t=r/k .
$$
This interval suffices by (OP2) in [the two-point estimate](outer2.md). Each row has two endpoints of $v$ in thousandths, a slope $\alpha$, a constant $c$, and a list of terms $[j,p,a',w]$. The slope, constant and weights $w$ are stored in units of $10^{-11}$. The two kernel parameters $p,a'$ are stored in hundredths, with $a'=0$ unless $j=5$.

As in [the earlier scalar comparison](innerband.md), the inequality to check is
$$
       \frac{1+\alpha y}{1+y^2}\le c+\sum w f_j(y)                 \tag{OT4}
$$
starting at $y=5.78/(b/1000)^2$ rounded down to a multiple of $2^{-34}$. This lower limit is justified by Faber–Krahn as in [the reciprocal-derivative note](inverse.md). For types $0$ through $3$ the functions $f_j$ are
$$
 L_p,\quad (u_p/2-u_p^2)L_p,\quad (1+u_p)L_p,\quad
                    (1+u_p-2u_p^2)L_p .
$$
Types $4,5$ use the first and second test functions in (OT3), respectively, with $a=a'$ in the second test.

### 3. Checking the continuous spectral variable

The [verifier](verify_outer3.py) combines terms with the same value of $p$ into a polynomial of degree at most two in $u_p$ times $e^{-u_p}$. The mixed term in (OT3) contributes at both parameters. Each coefficient is rounded down in units $10^{-15}$, which is safe for every $u_p\ge0$. Write $D(y)$ here for the resulting right side of (OT4) minus its left side.

On each octave $[b_0,2b_0]$ use a bound $M$ on $|D^{(4)}|$. The rational function contributes at most $27/\max(1,b_0^5)$ using the real part of $(1-i\alpha)/(1-iy)$ with $0\le\alpha\le1/2$. For a polynomial $P$ multiplying $e^{-u_p}$, the fourth derivative is
$$
                 p^8 (P-4P'+6P'')e^{-u_p}.
$$
Take absolute coefficient values, the upper endpoint for powers and the lower for the exponential. When the lower $u_p$ is at least 64 use $u_p^j e^{-u_p}\le10^{-15}$ for $0\le j\le6$, valid by monotonicity and the exponential series at 64. For the fourth derivative this uses $p^8=u_p^4/y^4$. The same exponential bound with $j\le2$ covers both function and derivative evaluations there. For $y\ge2^{20}$ all $u_p\ge64$ and the rational function is at most $2^{-20}$. The verifier checks the remaining tail against $c$.

For a subinterval $[x,x+h]$ take the four cubic Hermite coefficients in Bernstein form
$$
       D(x),\quad D(x)+hD'(x)/3,\quad
       D(x+h)-hD'(x+h)/3,\quad D(x+h).
$$
The criterion is that each is at least $Mh^4/384$. Indeed the Hermite error is bounded by $M(y-x)^2(y-x-h)^2/24$ from interpolation with repeated nodes. The verifier evaluates the coefficient lower bounds using directed integer arithmetic, subdividing on the mesh $2^{-34}$ if needed. The final octave is truncated to end at $2^{20}$.

### 4. The expectations and the continuous parameter comparison

Let $q=1/k$, $t=r/k$, $c_*=1.12837915<2/\sqrt\pi$. Use (E1) of [the heat note](heat_extra.md), with its proof retaining this lower bound on $2/\sqrt\pi$. In the order of the four original kernels the upper bounds are
$$
 \begin{aligned}
 &1-2c_*pt+1.387 p^2 t^2,\\
 &-(pq)^2/2+(T(2pRq)+U(pRq))/2,\\
 &1-c_*pt+T(pRq),\\
 &1-2c_*pt+T(2pRq),
 \end{aligned}
$$
where $T(z)=1.129z(1+z^2)e^{-1/z^2}/(2+z^2)$ and $U(z)=0.847z^3 e^{-1/z^2}$. The proof of (E1) uses the exact initial slope and $\mathbf E M=2r/\sqrt\pi$, so the same rounding improvement applies to all three linear terms. The other two bounds are (OT3). All positive tails increase with $q$. On a closed frequency cell freeze them at its smallest $k$, keeping $R$ from the original band. For $E_p$ the verifier rounds $\rho_*$ downward before evaluating $(1+b_p)e^{-b_p}$ since the latter decreases in $b_p$.

After taking expectations in (OT4) the result has the form
$$
 \operatorname{Re}F+\alpha\operatorname{Im}F\le
     L=C+B_1t+E q^2+G t^2+\text{tails},
         \qquad B_1,E\le0,\quad G\ge0 .
$$
For $J=\sqrt2t+vt^2$, positivity of $\operatorname{Re}F$ gives $|F|^2\le (L-\alpha J)^2+J^2$. The bound is convex in $v$, so each row needs only the two endpoints of its interval in $v$. It decreases in $t$ throughout the required range. Indeed put $q_*=1/l$, $t_*=Rq_*$, $V=2.829$ and $J_*=\sqrt2t_*+Vt_*^2$. The verifier checks
$$
 \begin{aligned}
 &\sqrt2>2Vt_*,\qquad g=C+B_1t_*+Eq_*^2-\alpha J_*>0,\\
 &-B_1-2Gt_*>0,\qquad
 g(-B_1-2Gt_*)>J_*(\sqrt2+2Vt_*).
 \end{aligned}
$$
This gives $L-\alpha J\ge g$ with derivative at most $B_1+2Gt_*$, and bounds $J,J'$ by $J_*,\sqrt2+2Vt_*$.

For a threshold $D$ on $k^2d$ substitute $t=q+Dq^3$ in this upper bound. As a disk lower bound use $1-\sqrt2q+q^2-0.45 q^3$ by (IB2) for $k\ge7.5$. For bands starting at or above 25 use $1-\sqrt2q+q^2-0.177q^3-0.804q^4$ by (OP4). The difference of the square of the disk lower bound and the upper bound on $|F|^2$ is a polynomial of degree at most twelve in $q$. The two rational bounds for $\sqrt2$ are used before squaring, rounding up in the disk subtraction and $J$, down in $-\alpha J$. All expressions to be squared are positive at these replacements.

Map each reciprocal interval affinely to $[0,1]$ and lower bound the transformed polynomial by its constant term plus the sum of its negative nonconstant coefficients. The verifier requires strict positivity. If necessary it divides the original frequency interval into two closed children, recomputing the frozen tails.

### 5. Combining the bands and reproducing the check

The first two lists prove (OT2). On $[67.5,90]$ the second and third lists give a threshold no larger than $l^2/4000$ for each band with left endpoint $l$. Thus for any $k$ in that range, $d>1/4000$ suffices. For $\sqrt{4500}\le k\le67.5$, $d>1/4000$ implies $k^2d>1.125$, also sufficient. In both ranges the remaining $d\le1/4000$ is covered by [the angular band estimate](bands.md) since $\sqrt{4500}>64$. Above 90 the same note applies without a perimeter restriction since $90^2>8000$. This proves the frequency claim of (OT1).

Finally, if $k^2d\ge1.365$ and $k\le7.5$, then $kd\ge0.182$ as required in [the contact comparison](contact.md). For larger $k$ use (OT2) and the frequency claim just proved. This establishes (OT1) including both endpoints.

For the [verification program](verify_outer3.py) use Python 3.10 or later with assertions enabled and the local exponential bounds in [verify_stronger.py](verify_stronger.py). From the directory containing all three lists run

    python -I -B verify_outer3.py

The [recorded run](verify_outer3-output.txt) includes each band and the counts of accepted cells. The optional search (ancillary file `search_outer3.py` omitted) uses SciPy with no arguments for the first list, with the option `--refine` for the second, and `--join` for the third. No numerical accuracy of the search is assumed.

---

<a id="part-24"></a>

## 24. A cubic identity for resonant log-radius perturbations

Zongzheng Zhang, Tsinghua University  
Research supplement for [PC-90962](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605)

Use the normalization of [the cylinder proof](shear-source.md).
Thus $B$ is the unit disk, $\Omega$ a bounded open convex section
of area $\pi$, $k=\sqrt\omega$ and $d=P(\Omega)/(2\pi)-1$.
The comparison is of the moduli of the integrated Dirichlet
responses to $(-\Delta+i\omega)u=1$. In this note $\Omega$
is not a disk.

**Theorem.** Strict comparison $|Q_\Omega|<|Q_B|$ holds if
$d\le0.0008$ at any frequency, if $d\le0.001$ for $k\ge22$,
or for every convex section if $\omega\ge1100$.

Here is a separate all-frequency result on low harmonics.
Take an interior origin, write the polar radius as $e^h$ and
suppose $h_1=h_{-1}=0$. Subscripts denote Fourier coefficients
using angular average. Put
$$
 \sigma^2=\sum_m m^2|h_m|^2,\qquad
 S^2=\sum_{|m|\ge4}m^2|h_m|^2 .
$$
Strict comparison holds if **any column** is satisfied.
$$
 \begin{array}{c|rrrrrr}
 \sigma\le&0.080&0.090&0.100&0.105&0.110&0.120\\
 S/\sigma\le&0.150&0.100&0.070&0.050&0.030&0
 \end{array}                                                     \tag{T5}
$$
In particular the second and third harmonics can occur
simultaneously at any relative phase. The first five columns
permit infinitely many additional harmonics.

We use the [low-frequency comparison](mixed3.md) and
[the two-time heat bounds](outer3.md) at the ends. The main
new step is a bound on all the three-mode interactions beyond
the exact quadratic term (Cyl9). It will also
prove the following sufficient graph conditions, again with
vanishing first harmonic. In a row all four bounds are required.
Write $\rho=(\operatorname{ess\,sup}h'-\operatorname{ess\,inf}h')/2$.
$$
 \begin{array}{r|rrrr}
 k & \|h'\|_\infty\le\delta& \sigma\le s_* & \|h\|_\infty\le H &\rho\le r_*\\ \hline
 [4.69,22]&0.336&0.051&0.057&0.297\\
 {[22,67.5]}&0.365&0.057&0.065&0.320
 \end{array}                                                       \tag{T6}
$$
The arguments below use Lipschitz graphs. In particular they do
not require strictly positive curvature.

### 1. The cubic polynomial

Use $s=ik^2$, $V_j(t)$, $D_j$, $W_j$, $A$, $b_j$ from the cylinder
proof. Write $\alpha=A/|A|$, $p=1+D_1$, $q=1/p$, and set
$$
 L_j=D_j-D_1,\quad U_j^*=L_j+s\partial_s L_j,\qquad
 W^*=2s\partial_s D_1-D_1-1/2 .
$$
The stars on these last two symbols distinguish them from the
response profiles. Let $\mathcal D$ have Fourier multiplier $D_{|m|}$.
For
$$
        \mathcal Z=(1-Q_\Omega/Q_B)/(2|A|)
$$
the quadratic term is $\alpha\sum_m L_{|m|}|h_m|^2$. We claim
that the cubic term is $\alpha$ times
$$
 \mathcal T(h)=\left\langle h(h')^2-h(\mathcal D h)^2
            +p h^2\mathcal D h-\frac{p^2+2p-s-2}{3}h^3\right\rangle .
                                                                   \tag{T7}
$$
The homogeneous terms here are taken after subtracting the
first-order area multiplier times the **exact** area difference.

To see this, first take a trigonometric polynomial $h$ and move
the log radius to $\epsilon h$, temporarily allowing area change.
Let $u_\epsilon$ be the solution, $\tau=\log r$ in physical
coordinates, and $Q(\epsilon)$ the integral. By the first
variation in [the extremal note](extremal.md), or direct
differentiation of the equation,
$$
 Q'(\epsilon)=2\pi\left\langle
       h(1+\epsilon^2(h')^2)
       (\partial_\tau u_\epsilon|_{\tau=\epsilon h})^2\right\rangle .
$$
Indeed the normal component of the velocity times the line element
is $he^{2\epsilon h}\,d\theta$ and the gradient is normal at the wall.
At $\tau=0$ the first three radial derivatives of the disk solution
are $-q,-1,-2-sq$. The first and second Eulerian coefficients of
$u_\epsilon$ are homogeneous solutions with disk boundary values
$q h$ and $h^2/2-qh\mathcal D h$, respectively, by expanding the
zero boundary data. These finite sums extend past the unit circle.
Their approximation has trace error $O(\epsilon^3)$ in every
fixed smooth norm, hence also gradient error $O(\epsilon^3)$
at the moving boundary by elliptic regularity on a uniformly smooth
family, or by pulling back to the disk with a smooth cutoff near
the origin. Thus $\partial_\tau u_\epsilon/q$ there has coefficients
$$
 -1,\quad (\mathcal D-p)h,\quad
 -(p+s/2)h^2+h(sh-h'')+\mathcal D(ph^2/2-h\mathcal D h).
$$
Subtract $q^2$ times the area derivative. At order two in the
derivative, use bilinear symmetry of $\mathcal D$ and
$\langle h^2 h''\rangle=-2\langle h(h')^2\rangle$.
Integration in $\epsilon$, with the sign of $1-Q/Q_B$, gives
(T7) since $A=\pi q^2/Q_B$.

In the pulled-back energy the only pure area term is proportional
to $\langle e^{2h}-1\rangle$. Indeed for variable area the formula
in §4 of the cylinder proof reads $Q=|\Omega|/s-2\pi\mathcal L_h/s^2$.
The first-order coefficient determines this proportionality, as
the rest starts quadratically. The correction to the stationary
trial starts in order four since the residual starts quadratically.
Thus (T7) also equals the normalized cubic terms of that trial.
This identifies the polynomial whose higher-order errors will be
estimated in §3. The identities extend to Lipschitz $h$ by smooth
Fourier means, converging uniformly and in $H^1$ with uniformly
bounded slopes and almost everywhere derivative convergence.
The trial fields converge in the energy norm by (Cyl8) with the
mode estimates below, and products with the slopes converge in
$L^2$ by dominated convergence on the limiting fields.

### 2. Summing the interactions

Let $\mathcal B=\sum_{|m|\ge2} b_{|m|}|h_m|^2$, where
$b_j=\operatorname{Re}(\alpha L_j)$, and put
$\beta_m=b_{|m|}|h_m|^2/\mathcal B$ for $|m|\ge2$,
$\beta_0=|h_0|^2/(k\mathcal B)$. The nonconstant weights sum
to one. All $b_j$ with $j\ge2$ are positive by §5.
For $i,j\ge0$, $n=i+j$, write
$$
 \begin{aligned}
 F_{ij}&=W^*+U_i^*+U_j^*+U_n^*
            +\tfrac12(L_n-L_i-L_j)^2-2L_i L_j,\\
 G_{ij}&=F_{ij}+2L_i L_j,\qquad
 R_j^*=\frac{|L_j|^2}{j b_j}\quad(j\ge2).
 \end{aligned}                                                     \tag{T8}
$$
By the Riccati identity $2s\partial_sD_j=j^2+s-D_j^2$,
$F_{ij}$ is three times the symmetrized multiplier of (T7) at
$(i,j,-n)$. Indeed the derivative term gives $i^2+ij+j^2$
after multiplication by three. The other terms give minus the
three pairwise products of $D_i,D_j,D_n$, plus $p$ times their sum
minus $p^2+2p-s-2$. Consequently
$$
 \begin{aligned}
 \mathcal T={}&F_{00}h_0^3/3+2 h_0\sum_{j\ge2}F_{0j}|h_j|^2\\
 &+2\sum_{i,j\ge2} F_{ij}\operatorname{Re}(h_i h_j\bar h_{i+j}).
 \end{aligned}
$$
The final sum is over ordered pairs. Introduce $g=h'$ for (T6),
and for (T5) remove from $h'$ both signs of orders 2 and 3.
Let $s_g=\|g\|_2$ and $\rho_g$ be half its essential oscillation.
Only coefficients of order at least four occur as outputs.

Section 5 proves
$$
  \sup_{n\ge4}\sum_{i+j=n,\ i,j\ge2}
       \frac{|G_{ij}|^2}{2n^2 b_i b_j}\le 2.32^2 .                 \tag{T9}
$$
By Cauchy–Schwarz for each output, and then again over the outputs,
the $G$ contribution divided by $\mathcal B$ costs at most
$2.32 s_g$. Indeed $\sum_{n\ge4} n^2|h_n|^2\le s_g^2/2$
and $\sum_{i,j\ge2}b_i b_j|h_i h_j|^2=\mathcal B^2/4$.

For the separated product in (T8) let
$H_+(t,\theta)=\sum_{j\ge2}L_j h_j e^{-jt+ij\theta}$.
If $c$ is the midpoint of the essential range of $g$, then
$$
 \sum_{i,j\ge2}L_i L_j h_i h_j\bar h_{i+j}
     =\mathrm i\int_0^\infty\langle (g-c)H_+^2\rangle\,dt .
$$
Here $\mathrm i$ is the imaginary unit. For every output $n=i+j\ge4$,
$g_{-n}=-\mathrm i n\bar h_n$ and $\int_0^\infty e^{-nt}dt=1/n$.
The constant $c$ drops out. In contrast, the integral of
$\langle|H_+|^2\rangle$ equals $\sum_{j\ge2}|L_j h_j|^2/(2j)$.
Thus the displayed sum has modulus at most
$\rho_g\sum_{j\ge2}|L_jh_j|^2/(2j)$. Write $S_+$ for that sum
and $S_-$ for the one with reflected graph, conjugating the $h_j$
but keeping the same $L_j$. The product contribution is
$-2(S_++S_-)$, so after division by $\mathcal B$ its cost is at most
$\rho_g\sum_{|m|\ge2}R_{|m|}^*\beta_m$. We retain twice this
bound in (T10) to match the conservative certificate.
Truncations of $H_+$ converge in $L^2(dt\,d\theta)$ by the displayed
squared norm and $g$ is bounded. The series on the left also converges absolutely. With $A_j=L_jh_j$, its absolute sum is at most $\|A\|_2^2\sum_n|h_n|$ by Cauchy–Schwarz at each output. This is finite since $L_j=O(j)$ and $h$ is Lipschitz. The identity thus applies by passage
to the limit without absolute summability of the slope coefficients.

Finally §5 gives $|F_{0j}|\le 8 b_j$ for $j\ge2$ and
$k|F_{00}|/3<2$. We obtain
$$
 \frac{|\mathcal T|}{\mathcal B}\le
 (8+2\beta_0)|h_0|+2.32 s_g+
     2\rho_g\sum_{|m|\ge2}R_{|m|}^*\beta_m .                      \tag{T10}
$$

### 3. A projected estimate on the stationary correction

Write $\nabla_h v=(v_t,v_\theta+h'v_t)$, $j=e^{2h}$ and
$D v=k e^{-t+h}v$. The bilinear form $a_h$ in the cylinder proof
has gradient part $\int\nabla_h v\cdot\nabla_h w$ and mass part
$i\int Dv\,Dw$. We use a simple estimate. Suppose
$a_h(e,v)=\ell(v)=\int(F\cdot\nabla_h v+M Dv)$ on zero-trace tests.
Write $a=\operatorname{Re}e$, $b=\operatorname{Im}e$ temporarily.
For $\eta>0$ put $P_\eta=((1+\sqrt{1+\eta^2})/2)^2$.
Then
$$
 \operatorname{Re}a_h(e,e)-\operatorname{Re}\int F_2^2
       \le P_\eta(\|F\|^2+\|M\|^2/\eta).                           \tag{T11}
$$
Indeed $\ell(\bar e)=\|\nabla_h e\|^2+i\|De\|^2$, so
$$
 \operatorname{Re}a_h(e,e)=
 2\operatorname{Re}\ell(a)+\eta\operatorname{Im}\ell(\bar e)
                   -\|\nabla_h e\|^2-\eta\|De\|^2 .
$$
Complete squares in the gradients of $a,b$ separately. For a
component $X+iY$ of $F$ the upper bound is
$(X+\eta Y/2)^2+\eta^2X^2/4$. For the second component subtract
$X^2-Y^2$, interchanging the diagonal entries of the matrix.
Both largest eigenvalues are $P_\eta$. For the mass the cost is
the same quadratic divided by $\eta$. This proves (T11).
Omitting the subtraction and rotating both $e,\ell$ by any phase
also gives $|a_h(e,e)|\le P_\eta(\|F\|^2+\|M\|^2/\eta)$.

Apply this to the residual of §5 of the cylinder proof, scaled
by $\sqrt{\alpha}/(D_0\sqrt{\mathcal B})$. The sign of the solution
to the residual equation is immaterial since its energy is quadratic.
Before scaling we have exactly
$$
 F=(h' B,h'w_t),\qquad
 M=i k e^{-t-h}\{(j-1)w+(j-1-2h)y_0\}.
$$
Here $B$ denotes the angular gradient of the linear trial as
in that proof. In particular the apparent extra $(h')^2 w_t$
in the first component is already contained in the second
component acting on $\nabla_h v$. The subtracted square in
(T11) is precisely the quartic angular term of the trial.
The trial-to-stationary change has negative sign.

Use $Y,U,Z,M_0$ for the four normalized norms of §3 of
[the band estimate](bands.md), reserving $M_0$ for the fourth
norm to avoid confusion with the mass source above. Put
$G^2=(\|h' B\|^2+\|h'w_t\|^2)/(|D_0|^2\mathcal B)$.
The total possible decrease in the real part of $\mathcal Z/\mathcal B$
after the quadratic and cubic terms is bounded by
$$
 P_\eta G^2+2H^2 e^{2H}
 \left[1.67Z^2+0.67M_0^2+\frac{4P_\eta}{\eta}(Z^2+M_0^2)\right].    \tag{T12}
$$
In fact the mass source after scaling has norm at most
$2He^H(Z+M_0)$, by $|(j-1)e^{-h}|\le2He^H$ and
$|(j-1-2h)e^{-h}|\le2He^H |h|$ from Taylor's integral
remainder. The trial mass terms beyond cubic order cost at most
$2H^2e^{2H}(Z^2+4M_0 Z/3)$ by the next Taylor remainder.
Use $2M_0Z\le M_0^2+Z^2$ in both estimates.
For the absolute error add at most $G^2$ to (T12), for the
unsubtracted angular term.

### 4. Combining the costs

Let $f=h-h_0$. Area gives $h_0=-\frac12\log\langle e^{2f}\rangle$,
so $0\le-h_0\le e^{2\|f\|_\infty}\langle f^2\rangle$.
When $\|f\|_\infty\le0.11$ this gives
$$
 |h_0|\le0.32\sigma^2,\qquad
 \beta_0\le \frac{e^{4\|f\|_\infty}\sigma^2}{4\cdot0.71},
$$
using $\langle f^2\rangle\le\sigma^2/4$ and §5.
By Cauchy–Schwarz $\|f\|_\infty\le
\sqrt{\pi^2/3-2}\,\sigma$. Thus in (T6) $\beta_0\le0.48 s_*^2$
since $\|f\|_\infty<0.065$. In (T5) use instead
$\|f\|_\infty\le0.85\sigma+0.76 S$, by splitting the sum after
order three. Consequently $\beta_0\le0.65\sigma^2$ and $H=0.85\sigma+
0.76 S+0.36\sigma^2$ suffices with $H<0.11$ in every column.
In both cases $(8+2\beta_0)|h_0|\le3\sigma^2$.

The target is to show that the sum of (T10), (T12), the constant
quadratic cost $0.7\beta_0$, and $30\cdot0.45\sigma^2/k$ is strictly
less than one. Indeed the nonconstant quadratic contribution
to the real part of $\mathcal Z/\mathcal B$ is one. For the
absolute value this term costs at most $2.75$, and by the preceding
paragraphs the additional cost beyond one for the other terms
is at most $G^2<1$. Thus $|\mathcal Z|\le5\mathcal B$.
Since $\mathcal B\le0.45\sigma^2/k$ and $|A|\le1.2$, the
target implies $\operatorname{Re}\mathcal Z>|A||\mathcal Z|^2$.
This is equivalent to strict amplitude comparison.

#### 4.1. General mixtures

In (T6) take $\eta=0.42$ and $t_*=0.06$. Set $w_*=0.100$ in
the first row, $0.085$ in the second. Use $(Y_n,U_n,Z_n,M_n)$
as defined immediately before (E4) of the band estimate, with
$b_0=1/k$ for the weight only. By Parseval the four squared
norms have upper bounds given by the $\beta_m$ sums of their
squared mode estimates. For $G^2$ use
$$
      G^2\le\sum_m\beta_m g_{|m|}(Y_{|m|}^2+U_{|m|}^2),
$$
where the three factors are
$$
 \begin{aligned}
 g_0&=(1+1/w_*)(1+1/t_*)s_*^2,\\
 g_2&=(1+1/w_*)(1+t_*)\,2s_*^2,\qquad
 g_n=(1+w_*)\delta^2\quad(n\ge3).
 \end{aligned}
$$
Indeed separate the orders at least three from the rest, then the
two modes of order two from the mean, as in (E6). Multiplication
by $h'$ on a function of modes $\pm2$ costs at most $\sqrt2\,s_*$
in norm. This argument applies to the two-component field as well.

Thus evaluate $2r_*R_n^*$ plus (T12) mode by mode using $G^2$
replaced by $g_n(Y_n^2+U_n^2)$. Take the maximum over $n\ge2$.
Add $0.48s_*^2$ times the zero-mode value of (T12) and add
$$
          2.32s_*+3s_*^2+0.48s_*^2\cdot0.7+0.45s_*^2\cdot30/K,
$$
where $K$ is the row's lower endpoint. The [joint verifier](verify_joint.py)
checks this sum is less than one on every closed cell.
This proves (T6).

#### 4.2. Dominant second and third harmonics

Write $h=h_0+h_L+h_T$ with low absolute orders 2 and 3 and all
higher orders in the tail. In the column with limits $s_*,v_*$ in
(T5) use $T_*=s_* v_*$ and
$$
  \sum_{|m|\ge4}\beta_m\le
     b_*=\frac{0.45v_*^2}{0.17(1-v_*^2)} .
$$
Here $k b_n/n^2\ge0.17$ at $n=2,3$ by §5. The log radius of a
convex section satisfies $h''\le1+(h')^2$ in distributions,
by applying the support inequality to the polar support $e^{-h}$
and the chain rule. Equivalently one can first smooth the polar
support by circular convolution. Then the positive radii and
derivatives converge uniformly and in $L^2$ respectively.
For $u=h'$ this also gives $(\arctan u)'\le1$ by the smooth
approximation. At a positive value $a$ trace backward at least
$\arctan a$ radians. The slope there is bounded below by
$\tan(\arctan a-t)$ at backward distance $t$. For a negative
value use the forward direction with signs reversed. Hence
$a-\arctan a\le2\pi \sigma^2$ for either absolute extreme.
In this argument and §6 the representative inequality holds
at Lebesgue points by the distributional derivative bound.
Thus $\|h'\|_\infty\le0.705$ when $\sigma\le0.12$, since
$0.705-\arctan(0.705)>0.0909>2\pi(0.12)^2$.

By Cauchy–Schwarz $\|h_L''\|_\infty\le\sqrt{26}\sigma$, so
$h_T''\le2.11$. For $g=h_T'$ the positive and negative extreme
values give disjoint triangular bounds on the squared integral,
of areas $a^3/(3\cdot2.11)$ and $b^3/(3\cdot2.11)$ for absolute
extremes $a,b$. This follows by the same one-sided derivative
argument, and the intervals are disjoint up to endpoints
because the signs differ. Thus
$$
 \rho_g\le(3\pi\cdot2.11 T_*^2)^{1/3},\quad
 \|h'\|_\infty\le D_*=2s_*+(6\pi\cdot2.11 T_*^2)^{1/3}.
$$
Use $s_g\le T_*$ in (T10), and
$\sum R_{|m|}^*\beta_m\le0.69+0.40b_*$ over nonconstant modes.

For real functions $v$ supported on $\{\pm2,\pm3\}$ one has
$\langle v^4\rangle\le(9/4)\langle v^2\rangle^2$. Indeed if
the two energies are $A,B$ the fourth moment is
$3(A^2+B^2)/2+6AB$. Hence multiplication by $h_L'$ on these
four modes costs at most $1.5s_*$ in norm by Hölder, also
for complex fields by treating components separately.
Multiplication by $h_T'$ on the same modes costs at most $2T_*$.
By §5 the following estimates therefore suffice with $b_0^*=0.65s_*^2$.
$$
 \begin{aligned}
 G&\le(1.5s_*+2T_*)\sqrt{2.20^2+1.07^2}
      +D_*\sqrt{b_*}\sqrt{1.79^2+0.97^2}+1.94s_*\sqrt{b_0^*},\\
 Z^2&\le1.15^2+1.94^2 b_0^*,\qquad
 M_0^2\le1.07^2+0.98^2 b_0^* .
 \end{aligned}
$$
Take $\eta=0.70$, use $k\ge4.69$ in the target, and substitute
the stated column bounds. The joint verifier checks that each
result is below $0.97$. For $k<4.69$ or $k>67.5$ use the global
end estimates. This proves (T5).

### 5. Mode estimates, certificates and tails

The three new verifiers use python-flint 0.9.0 with assertions
enabled. The cells in $k$ have endpoints in thousandths. Starting
at the left endpoint of a band in those units, increase by its
integer quotient by 120, clipping to the end of the band. The
[recorded cubic test](verify_triples-output.txt) lists the nine
bands. In a cell $[l,h]$ use $N=\lceil14 h\rceil$ with $h$ here
in ordinary units. The 327 closed cells cover $[4.69,67.5]$.

#### 5.1. Enclosing the disk data

At $s_0=iw$, $w=(h^2+l^2)/2$, use the disk recurrence of (3)
in [the stability proof](proof.md), started at $J=N+55$
with $|D_J-J|\le w/(2J+2)$. Set $s=s_0(1+u)$ with
$|u|\le\epsilon=(h^2-l^2)/(2w)$. For $t=D_j(s_0)$ the first
four Taylor coefficients of $D_j$ in positive degrees are
$$
 a=(j^2+s_0-t^2)/2,\quad b=(s_0/2-(1+t)a)/2,\quad
 c=(-(2+t)b-a^2/2)/3,\quad d=(-(3+t)c-ab)/4 .
$$
These follow from the Riccati identity. Each positive-degree
coefficient has modulus at most $\operatorname{Im}t$.
Indeed the Wronskian gives
$$
 D_j(s)-D_j(s_0)=(s-s_0)\int e^{-2t'} V_j(s,t')V_j(s_0,t')\,dt' .
$$
The Neumann expansion of $V_j(s)$ around $s_0$ uses the
zero-Dirichlet radial resolvent at $s_0$ times $-s_0 u$,
of norm at most $|u|$ in the radial area norm. This is the
spectral theorem for the nonnegative angular Dirichlet Laplacian.
Use $w\int e^{-2t'}|V_j(s_0,t')|^2dt'=\operatorname{Im}t$.
Thus the value remainder costs at most
$E=\operatorname{Im}t\,\epsilon^5/(1-\epsilon)$ and its
$(1+u)\partial_u$ derivative at most
$E(1+\epsilon)(5-4\epsilon)/(\epsilon(1-\epsilon))$.
Use sums of these radii for differences, combining coefficients
before evaluation. For $W^*$ combine the derivative and value
polynomials first as well.

The [cubic verifier](verify_triples.py) checks
$$
 \begin{gathered}
 |A|\le1.2,\quad\operatorname{Re}\alpha\ge0.973,\quad
 |\operatorname{Im}\alpha|\le0.22,\quad |D_0|\ge0.9k,\quad
 \operatorname{Im}D_0\le0.76k,\\
 0.5\le\operatorname{Re}D_1/k\le0.74,\quad |D_1|\le1.03k,\quad
 \operatorname{Im}D_1\le0.76k,\\
 k|W^*|\le1.6,\quad k|U_0^*|\le1,\quad k|L_0|\le0.7 .
 \end{gathered}
$$
For $2\le j\le N$ it also verifies
$$
 \begin{gathered}
 0.71/k\le b_j\le0.45 j^2/k,\quad |L_j|\le2.75 b_j,\quad
 R_j^*\le1.09,\\
 |j-L_j|\le1.16\min(j,k),\qquad
 |U_j^*|\le\min(1.15j,1.21 b_j).
 \end{gathered}                                                    \tag{T13}
$$
The joint verifier checks $k b_j/j^2\ge0.17$ and $R_j^*\le0.69$
for $j=2,3$, and $1+\operatorname{Re}D_1\ge0.65k$.

Here are the extensions needed beyond $N$.
For $j\ge 7k$, $|D_j-j|\le k^2/(2j+2)$, and the same bound
applies to $s\partial_s D_j$ by the Wronskian. Thus
$b_j\ge0.973j-0.91k\ge0.83j$ by the real part bound
$\operatorname{Re}D_j\ge j$ and the above imaginary part estimates.
Also $|D_1+s\partial_sD_1|\le1.7 k$ by $W^*$.
For $j>N$, $|j-L_j|\le1.16k$,
$|U_j^*|\le j+k^2/(j+1)+1.7k\le1.30 b_j$.
Writing $L_j/j=X+iY$ gives
$1-0.74/14\le X\le1$ and $|Y|\le0.76/14$.
Consequently $R_j^*\le1.05$, using
$$
 \frac{X^2+(0.76/14)^2}{0.973X-0.22\cdot0.76/14}
$$
at $X=1$, since this function increases on that interval.
For $k\ge22$ use $0.998,0.053$ in place of $0.973,0.22$ by
the phase estimate in [the band proof](bands.md), giving $1.01$.
These bounds also imply the first two bounds on $b_j,|L_j|$
in (T13) in this tail. The stated bounds on $F_{0j},F_{00}$
now follow by (T8) and the triangle inequality, since the squared
difference in $G_{0j}$ is $L_0^2$.

#### 5.2. The cubic convolution certificate

For $4\le n\le N$, enclose $L_j,U_j^*$ by complex disks with
integer centers and radii in units $1/S_0$, $S_0=10^8$.
For $U_i^*+U_j^*+U_n^*$ use the sum of the three radii enlarged
by the bound on $|W^*|$. For $L_n-L_i-L_j$ write its integer
center as $u+iv$ and radius as $r$. Squaring costs at most
$r(2(|u|+|v|)+r)$ in the squared scale. Thus the code encloses
$G_{ij}$ in units $1/(2S_0^2)$, rounding the modulus of its
center upward by integer square root plus one. Use downward
integers for $b_j$ in units $1/S_0$. Square and divide with
upward rounding, counting both orders for unequal indices.
This tests (T9) directly.

For $n>N$ let $2\le i\le j$, $i+j=n$. Then $j>7k$.
Writing $D_j=j+d_j$, we have
$$
 |L_n-L_i-L_j|\le |i-L_i|+|d_n|+|d_j|
             \le1.16\min(i,k)+k/7 .
$$
Here $1/14+1/28<1/7$. Also
$$
 |W^*|+|U_i^*|+|U_j^*|+|U_n^*|\le2.45 n .
$$
Indeed use $|U_l^*|\le l+k^2/(l+1)+1.7k$ for $l=j,n$
and $1.15i$ for the other term. The latter bound also holds
for $i>N$ by $i>14k$. Therefore $|G_{ij}|/n$ is bounded by
$$
 J_i=2.45+\frac{(1.16\min(i,h)+h/7)^2}{2N}.
$$
Use $b_j\ge0.415n$ and sum the two orders together. Up to $i=N$
the cost is bounded by $\sum_{i=2}^N J_i^2/(0.415N b_i)$.
For $i>N$ use $b_i\ge0.83N$ and at most $n/2$ terms, giving
the additional bound $J_N^2/(2\cdot0.415\cdot0.83 N)$.
The verifier checks the sum is below $2.32^2$ on each cell.

#### 5.3. Bounds for the response profiles

For $k\ge22$ we may use the general row I estimates in
(E4) of the band proof. In the joint test we retain more detail
for $n\le\lceil4h\rceil$. Use
$S_n\le\min(0.77/k,1/(2n))$ and $M_n\le0.88/\sqrt{k b_n}$.
When $n\le l/2$, the same small-mode calculation there before
lower bounding $b_n$ gives
$$
 (U_n,Z_n)\le
 \frac{(0.843,0.85)+(0.694,0.98)(n^2-1)/l}{\sqrt{l b_n}} .
$$
Otherwise use the exponential estimate (E5), with $L=b_n/h$
using a lower endpoint of $b_n$ and the corresponding upper
and lower endpoints of $x=n/k$. In the additive error use
$k\sqrt{b_n/k}\ge\sqrt{l b_n}$. The derivation of (E5)
works for any $x>0$ with these data.

Below $k=22$ the [profile verifier](verify_profiles.py)
uses the same cells with $N'=\lceil4h\rceil$ and the preceding
Taylor procedure, starting instead at $N'+55$.
At the center evaluate the polynomial approximation for $V_j$
in $r=e^{-t}$ as the sum through degree index 90 of
$$
 r^j\sum_{a\ge0}\frac{(iw r^2/4)^a j!}{a!(a+j)!}
$$
divided by its value at one, for $1\le j\le N'$.
The last coefficient before normalization is below $10^{-42}$
in modulus and the subsequent ratio is below $0.015$.
The finite denominator modulus exceeds $0.99$. The absolute
coefficient sum is at most $e^{22}$ by the exponential series
and the central binomial bound. A first derivative costs at most
269 on the finite part and the tail remains geometric after
differentiation. Thus $10^{-20}$ added to each computed norm
more than covers the truncation error, including division by
$r$ for profiles vanishing at zero. The polynomial calculation
integrates the two squared real components against $r\,dr$.
For $S_n$ divide the mode by $r$ before integration. For the
derivative norm of $W_n$ take the ordinary $r$ derivative.

To extend to each whole cell, put
$E_j=\epsilon\sqrt{\operatorname{Im}D_j(s_0)}/(1-\epsilon)$.
The difference $G$ of the two profiles of order $j$ has zero
trace and solves the center equation with forcing
$-(s-s_0)e^{-2t} V_j(s)$. By the Neumann estimate above
and testing against $\bar G$,
$$
 \sqrt w\|e^{-t}G\|\le E_j,\qquad
 \|G'\|^2+j^2\|G\|^2\le E_j^2/2 .
$$
The latter follows by bounding the sum of the squared real
and imaginary energies by $E_j^2 w\|e^{-t}G\|^2$.
For the order-one contribution to $W_n$, use also
$\|(e^{-t}G)'\|^2=\int e^{-2t}(|G'|^2-|G|^2)\le\|G'\|^2$.
The [recorded ceilings](verify_profiles-output.txt) in thousandths
are the table in the joint verifier, grouped by $n=2$, $3$,
$4$ through $6$, then $7\le n\le h$ and $n>\max(6,h)$.
Both programs use the cell's right endpoint $h$ for grouping.
The table gives in particular $(Y_n,U_n,Z_n,M_n)\le
(2.20,1.07,1.15,1.07)$, and $(1.79,0.97,1.15,0.46)$
for $n\ge4$, as above 22.

For $x=n/k>4$ use $B_*=0.973x-0.91$ and
$$
 \begin{aligned}
 Y_n^2&\le x/(2B_*),\qquad U_n^2\le(x/2-0.36+3.71/x)/B_*,\\
 Z_n&\le(0.872+1/\sqrt{2x})/\sqrt{B_*},\qquad
 M_n\le0.98/(k\sqrt{B_*}).
 \end{aligned}
$$
Indeed $b_n/k\ge B_*$ by the same argument used for $j\ge7k$.
For $P=e^{-t}V_1$ the identity $P'=-s e^{-2t} V_0/D_0$
gives $\|P'\|^2/k\le0.94$. By Jensen as in the cylinder proof,
$\|V_n'\|^2/k\le x/2+0.75/x$ since
$\operatorname{Re}D_n/k\le x+1/(2x)$. Integrate the cross
term by parts using $P'(0)=-1-D_1$ and $P''=s e^{-2t}P-2P'$.
The remainder costs at most $2(1+2/(0.9k))/x<2.96/x$
after division by $k$, since $|V_n|\le e^{-nt}$.
This proves the derivative estimate. The others follow by
(Cyl2) with the bounds in §5.1. These decreasing bounds apply
at $x=4$ and at the lower endpoint of $n/k$ in each applicable
cell. At $x\ge14$ use $(0.75,0.76,0.40,0.06)$.
For the mean use $(0,1.94,1.94,0.98)$ from (Cyl7) adjusted
using §5.1. This completes the input to the joint test.

Run the following in order. Compare the first four profile rows
with the table in the last script. The [joint record](verify_joint-output.txt)
reports upper bounds in millionths, with mode zero denoting the
common tail estimate beyond $N$.

    python -I -B verify_triples.py
    python -I -B verify_profiles.py
    python -I -B verify_joint.py

### 6. From perimeter to a graph

We finish the proof of the theorem by converting the perimeter
bounds to (T6). Use §6 of the cylinder proof with initial Steiner
center, support function $H_s=1+d+\xi$, $D=2d+d^2$,
$\epsilon=d+\sqrt{3D/2}$ and $M=1+\epsilon$.
For $d\le0.001$ we have $\epsilon<0.056$ and
$\langle\xi^2\rangle\le D/3$.
Let $R$ be the initial radial function and $W=\langle(R-1)^2\rangle$.
Since $R\le H_s$ and $\langle H_s-R\rangle=d+W/2$ by area,
$$
 W\le d^2+D/3+2\epsilon(d+W/2),\qquad W\le0.83d .
$$
Consequently the first harmonic of $\log R$ is bounded by
$d+W(1+(1-\epsilon)^{-2})/2<1.9d$. The symmetric difference
with the unit disk has area at most $\pi(2+\epsilon)\sqrt W$.
Thus on $|p|\le6d$ the difference between the gradients of the
two potentials in the centering argument has Lipschitz constant
at most $2\pi(2+\epsilon)\sqrt W/(1-\epsilon-6d)^3<0.15\pi$.
Since $3.8+6\cdot0.15<6$, we can center within $6d$.

We improve the slope estimate by keeping the first Fourier
terms in the triangle test of that proof. For an absolute
support derivative $v$ use the triangle $\phi=(v-Mt)_+$ in
the corresponding direction. First $v\le0.36$ from the original
bound with $v\le M$. Now $|\phi_1|\ge\cos(0.18)\langle\phi\rangle$
by the length of its support. With $Y=\langle\phi^2\rangle$
Parseval gives
$$
 \begin{aligned}
 Y^2&\le D\left[Y-(2\cos^2(0.18)-1/2)\langle\phi\rangle^2\right],\\
 \frac{v^3}{6\pi M D}+(2\cos^2(0.18)-1/2)\frac{3v}{8\pi M}&\le1 .
 \end{aligned}
$$
Indeed the positive correction from $(n^2-1)^{-1}$ for
$|n|\ge2$ is at most $1.5\langle\phi\rangle^2$, while Parseval
omits the mean and both first harmonics. For the two deficit caps
$0.0008,0.001$, respectively, put $m=1-\epsilon-6d$.
At $v=\delta m-6d$ the second left side exceeds $1.017,1.010$
respectively at the caps, and increases for smaller $d$.
The one-sided derivatives obey the same bound. Thus after
centering the logarithmic slope is at most $\delta$, since it
is at most $(v+6d)/m$ with the supremal support derivative $v$.

By the perimeter estimate in §4 of the band proof,
$$
 \sigma^2\le d\left(\frac m{1+\sqrt{1+\delta^2}}-
                    \frac{(2-m)^2}{4(1+m)}\right)^{-1}.
$$
This gives $\sigma<0.0503,0.0569$ respectively.
The radial bounds $m\le e^h\le2-m$ imply $\|h\|_\infty\le
-\log m<0.057,0.065$ respectively. The disjoint intervals of §4.2
also give $\rho-\arctan\rho\le\pi\sigma^2$ by convexity of
$t-\arctan t$ for $t\ge0$, applied to the two absolute extremes.
At $0.297$ and $0.320$ the left side exceeds $\pi s_*^2$
for the respective rows. This gives (T6).

For $k<4.69$ use the comparison through 26. Above $67.5$ use
(OT1) since $67.5^2>4500$. The first two claims follow.
Finally suppose $\omega\ge1100$ and $k\le67.5$. We have $k>33$,
so $d\le0.001$ is already covered. If $d>0.001$ and $k\le40$,
then $\omega d>1.1$. If $40\le k\le67.5$ then $\omega d>1.6$.
Both suffice by (OT2). This proves the theorem.

---

<a id="part-25"></a>

## 25. A curvature measure and a weighted spectral test on log-radius graphs

PC-90962 · Local research supplement for [the resonance estimates](triples.md)

Let the area of a bounded convex planar section be $\pi$. Write $k=\sqrt\omega$, $d=P/(2\pi)-1$. Retain the cylinder coordinates and all notation of [the cubic proof](triples.md), in particular (T7)–(T13). Angular integration is normalized. The new argument also applies to sections with flat sides.

**Claim.** A nondisk satisfies $|Q_\Omega|<|Q_B|$ whenever any row applies.

| $k$ | Sufficient upper bound on $d$ |
|---|---|
| $[5.092,6]$ | 0.00175 |
| $[6,10]$ | 0.00190 |
| $[10,16]$ | 0.00205 |
| $[16,22]$ | 0.00210 |
| $[22,33.2]$ | 0.00205 |

As $5.092^2<26$ and $33.2^2>1100$, the existing global low and high bounds give the all-frequency condition $d\le0.00175$. By (OT2) a general section at $\omega\ge537$ with $k\le33.2$ is covered as well, since $537\cdot0.00205>1.1$. Thus the global high threshold is reduced to 537. These implications use the earlier local results, beyond the version in issue 9471.

### 1. From perimeter to slope

Use the Steiner origin and support function $H_s=1+d+\xi$, initially with zero first harmonic. Set $D=2d+d^2$, $\epsilon=d+\sqrt{3D/2}$, $M=1+\epsilon$, $m=1-\epsilon-4d$. As in §6 of the cubic proof, $\sum_{|j|\ge2}(j^2-1)|\xi_j|^2=D$, $\|\xi\|_\infty\le\sqrt{3D/2}$. For the initial radius $R$ one has $W=\langle(R-1)^2\rangle\le wd$, where
$$
 w=\frac{d+D/(3d)+2\epsilon}{1-\epsilon}.
$$
Since $H_s\ge R$, $\langle H_s-R\rangle=d+W/2$, and the linear term of $H_s-1$ has no first harmonic, the first coefficient of $\log R$ has modulus at most $cd$, where
$$
 c=\frac{1+w/2}{1-\epsilon}+\frac{d+D/(3d)}{2(1-\epsilon)^2}.
$$
Here we subtracted $\log H_s$, then used the Taylor remainder of $\log$ about one.

One can center $h=\log R_p$ with zero first harmonic by shifting the origin by $|p|\le6d$. Indeed put $e=(\cos\theta,\sin\theta)$, $\Phi(p)=\langle e\log R_p\rangle$. For a smooth section differentiate the radius at fixed direction, then integrate by parts to get
$$
 D\Phi(p)=\left\langle\frac{I-3ee^{\mathsf T}}{R_p}\right\rangle .
$$
In detail the radial derivative with respect to the origin gives $-(e-h'e^\perp)/R_p$ for the gradient of $h$. Now $h'/R_p=-(1/R_p)'$, giving the identity. On the stated ball $m\le R_p\le M+6d$. In particular $|\log R_p|\le-\log m$ and $|1/R_p-1|\le1/m-1$, since $m(M+6d)=(1+d)^2-(\sqrt{3D/2}+6d)^2<1$. Therefore $\|D\Phi+I/2\|\le\sqrt{11/8}(1/m-1)$ by the second moment of $1-3\cos^2\theta$. The checker verifies $c+6(1.174)(1/m-1)<3$, so $p+2\Phi(p)$ maps the ball to itself. Use its fixed point. For general convex sets one may pass from smooth strictly convex outer approximations with area renormalized to $\pi$, taking a limit of the centers. The inequalities ensuring the fixed point have strict margins.

At the Steiner origin the derivative of $H_s$ is bounded by $v$ if $v<0.50$ and
$$
 \frac{v^3}{6\pi M D}+1.37\frac{3v}{8\pi M}>1.
$$
Indeed use the triangle in §6 of the cubic proof of height $v$ if a larger absolute slope occurs. Its length is at most $0.50$, so $2\cos^2(0.25)-1/2>1.37$ suffices. After centering use
$$
 H=-\log m,\quad \delta=(v+6d)/m,\quad s_*^2=(4D/3+18d^2)/m^2.
$$
The bounds are $\|h\|_\infty\le H$, $\|h'\|_\infty\le\delta$, $\sigma=\|h'\|_2\le s_*$. To prove the last bound write $H_p$ for the shifted support, $y=H_p'/H_p$, $\alpha_0$ for normal angle. In the smooth strictly convex case $\theta=\alpha_0+\arctan y$ and $h'(\theta)=y$. The integral of $y^2 d(\arctan y)$ over a period is zero by the chain rule. Consequently
$$
 \sigma^2=\int y^2\,\frac{d\alpha_0}{2\pi}\le\frac{\langle(\xi')^2\rangle+|p|^2/2}{m^2}.
$$
Here $\langle(\xi')^2\rangle\le4D/3$. For the nonsmooth case use the same approximation and lower semicontinuity. All caps are evaluated at the upper endpoint of the allowed deficit. For smaller $d$ the same bounds apply by monotonicity, including the test at fixed $v$.

Write $g=h'$ and let $\rho$ bound half its essential oscillation. The checker chooses $\rho-\arctan\rho>\pi s_*^2$, sufficient by the two disjoint triangle bounds in the cubic proof. More generally if $a=\|g\|_\infty$, every continuous nonnegative $f$ satisfies
$$
 \langle f(|g|)\rangle\ge \frac1{2\pi}\int_0^a \frac{f(t)}{1+t^2}\,dt .
 \tag{R1}
$$
In the smooth case take the arc on which $g$ passes from zero to its positive maximum, or from its negative minimum to zero, choosing the larger extreme. Multiply $(\arctan g)'\le1$ by $f(|g|)$ and integrate using an antiderivative. No monotonicity is needed. For Lipschitz convex log graphs the polar-support smoothing of §4.2 in the cubic proof gives almost everywhere convergence of slopes along a subsequence, uniform boundedness and $\liminf a_j\ge a$. This proves (R1).

### 2. The main resonance cost

Here $g=h'$ and $\rho_g\le\rho$. The direct Fourier calculation
immediately before (T10) gives a cost at most $\rho R_j^*$ per
unit $\beta_j$ for the separated product. We use the slightly
larger nonnegative coefficient implemented in the spectral test,
$$
  (\rho+(1+\delta^2)/(2j))R_j^* .                                  \tag{R2}
$$
Thus the coarser allowance $2\rho R_j^*$ in (T10) may be
replaced by (R2). Positivity of $b_j$ is checked as in the cubic
proof. The slope estimate (R1) remains valid for nonsmooth graphs.

We further replace $2.32\sigma$ in (T10) by $s_*\sum_{|j|\ge2} c_{|j|}\beta_j$ where $c_n=2.25$ for $n\le3k_+$ and $1.85$ beyond, with $k_+$ the right cell endpoint. In (T9) use weights $c_i b_i,c_j b_j$. At outputs $n\le3k_+$ both weights use $2.25$, otherwise both factors are at least $1.85$. The corresponding squared sums before dividing by these factors are verified by [the grouped convolution test](verify_inner4_g.py) through $N=\lceil14 k_+\rceil$ and by the same analytic tail as in §5.2 of the cubic proof above $N$.

### 3. A weighted multiplication test

Set $\eta=1/2$, $p=P_\eta$ of (T11), $K$ the left endpoint, and
$$
 \begin{aligned}
 M(z,b)&=2H^2 e^{2H}\{1.67z^2+0.67b^2+(4p/\eta)(z^2+b^2)\},\\
 C&=3s_*^2+0.60s_*^2\{0.7+M(1.94,0.98)+0.6p(1.94)^2\}
                   +30(0.45)s_*^2/K,\\
 a_n&=1-C-s_*c_n-(\rho+(1+\delta^2)/(2n))R_n^*-M(Z_n,M_n),\\
 t_n&=p(Y_n^2+U_n^2)/a_n\quad(n\ge2),\qquad t_0=1/0.6.
 \end{aligned}
$$
Use $Y_n,U_n,Z_n,M_n$ as in (T12). The graph bounds have $H<0.11$ and $s_*<0.083$. For $f=h-h_0$, Cauchy–Schwarz gives $\|f\|_\infty\le \sqrt{\pi^2/3-2}\,s_*<0.11$. Thus §4 of the cubic proof gives $|h_0|\le e^{0.22}\sigma^2/4$ and $\beta_0\le e^{0.44}s_*^2/(4\cdot0.71)<0.60s_*^2$. With (R2) and the weighted convolution estimate it suffices to prove $a_n>0$ and
$$
 pG^2< \sum_{|j|\ge2}\beta_j a_{|j|}+0.6p(1.94)^2\beta_0 .
 \tag{R3}
$$
Indeed these are the costs in (T10), (T12) and §4. For clarity, they imply $G^2<1$ and $|\mathcal Z|/\mathcal B\le 2.75+1+1<5$ including the unsubtracted quartic cost. The last term of $C$ thus pays for $|A||\mathcal Z|^2/\mathcal B$ and strict amplitude comparison follows.

Let $m_1=g^2$. By the definition of $G$, it is the norm of multiplication by $g$ applied to a two-component field whose contributions at angular order $j$ have squared norms at most $\beta_j(Y_{|j|}^2+U_{|j|}^2)$, with the mean bounded by $1.94^2\beta_0$. A sufficient condition for (R3) is that multiplication by $g$ after the angular multiplier $\sqrt{t_{|j|}}$ have operator norm less than one on $L^2$ (set the first-harmonic multiplier to zero). Indeed divide each input mode by $\sqrt{t_{|j|}}$ before applying this operator. The squared norm of that input times $p$ is bounded by the right side of (R3). The scalar norm estimate applies componentwise and can be integrated in the radial variable.

Here is a finite rank criterion. Take $v\ge t_0$ dominating $t_n$ beyond a cutoff, with $v\delta^2<1$. Multiplying the operator by its adjoint gives an upper bound
$$
 v m_1 +\sum_{|j|\ge2} (t_{|j|}-v)_+
             |g e^{ij\theta}\rangle\langle g e^{ij\theta}| .
$$
Conjugate the sum by $(1-vm_1)^{-1/2}$ and bound its norm by the trace. This proves sufficiency of
$$
 2\,I(v)\sum_{n\ge2}(t_n-v)_+ < 1,\qquad
 I(v)=\frac{s_*^2-(\delta-\arctan\delta)/(2\pi)}{1-v\delta^2}
  +\frac{\operatorname{arctanh}(\sqrt v\,\delta)/\sqrt v-\arctan\delta}{2\pi(v+1)} .
 \tag{R4}
$$
In fact $\langle m_1/(1-vm_1)\rangle\le I(v)$. For the true absolute extreme $a$, apply (R1) to $t^2/(1-va^2)-t^2/(1-vt^2)$ on $[0,a]$, extending by zero. The resulting upper bound is the formula for $I$ with $\delta$ replaced by $a$. It increases up to $\delta$, since the derivative equals $2va(s_*^2-(a-\arctan a)/(2\pi))/(1-va^2)^2$. The last numerator is nonnegative by the checked $\delta-\arctan\delta<2\pi s_*^2$.

### 4. Mode profiles and the infinite tail

Use [the profile test](verify_inner4_profiles.py) on the grid of (T13) up to $k=33.2$, clipping the last cell to this endpoint. For each cell it produces [integer ceilings](inner4_profiles.json) on $1000(Y_n,U_n,Z_n,M_n,R_n^*)$ through $n=\lceil 4k_+\rceil$. The proof of the interval extension is the same as in §5.3 of the cubic note. For the increased cutoff the denominator and term 90 are still checked individually ($>0.99$ in modulus and $<10^{-42}$ respectively). The ratio beyond that term is below $0.034$, the absolute coefficient sum is at most $e^{33.2}$ and the highest degree at most 313. Thus the same additive $10^{-20}$ covers the normalized truncation errors, also for the first derivative and after division by the radial variable for positive powers. The precision here is 220 bits.

For the remaining modes let $u=k/n\le1/4$, $P=e^{-t} V_1$, $E=e^{-nt}$. We use the following estimates in addition to (T13).
$$
 |P'|\le1.12 k,\qquad |V_n-E|\le \frac{k^2 t}{2n}E,\qquad
 \|P'\|^2/k\le k\,\operatorname{Im}D_0/|D_0|^2=:Z_0 .
$$
The first and third follow from $P'=-s e^{-2t}V_0/D_0$, $s=ik^2$, and $|V_0|\le1$. For the second, apply the positive Dirichlet inverse of $-\partial_t^2+n^2$ on the half-line to a source bounded by $k^2 E$ using $|V_n|\le E$. Thus
$|P\bar V_n-E|\le(1.12+u/2)kt E$. It follows by integration that $\operatorname{Re}\int e^{-2t}P\bar V_n\,dt\ge0$ since $(1.12+u/2)k<n+2$.

Write $c_0\le\operatorname{Re}D_1/k\le c_1$ and $1/8<\operatorname{Im}D_1/k\le c_2$ using the checked enclosures. Put $B=(\operatorname{Re}\alpha)(1-c_1u)-|\operatorname{Im}\alpha|c_2u$ and $C_0=Z_0-2(c_0+1/k)$. Since $0\le\operatorname{Im}D_n\le k^2/(2n+2)$,
$$
 \begin{aligned}
 b_n/n&\ge B,\qquad R_n^*\le\{(1-c_0u+u^2/2)^2+c_2^2u^2\}/B,\\
 Z_n^2&\le(0.76+u/2)u/B,\qquad M_n\le(0.98/k)\sqrt{u/B},\\
 Y_n^2+U_n^2&\le
 \{1+u^2/2+C_0u+(2.24+u)u^3+4.48u^2/k\}/B.
 \end{aligned}
$$
Here the bound on $Z_n$ uses the positive cross integral above and $k\int e^{-2t}|P|^2\le\operatorname{Im}D_1/k$. For the last row, before division by $b_n$, integration of the derivative cross term gives
$$
 \operatorname{Re}D_n+\|P'\|^2-2\operatorname{Re}(1+D_1)
       +2\operatorname{Re}\int P''\bar V_n\,dt .
$$
Use $P''=ik^2 e^{-2t}P-2P'$. The real part from $ik^2 e^{-2t}E$ vanishes, so the previous error bound gives the term $(2.24+u)u^3$ after division by $n$, and $2P'$ gives the other term. The checker covers $u\in[0,1/4]$ by 50 closed intervals. The sign $C_0<0$ is checked before using its lower $u$ endpoint. Choose $v$ as the larger of 1.7 and the maximum of the upper bounds on the infinite tail of $t_n$.

### 5. Verification

From this directory with python-flint 0.9.0 and assertions enabled run

~~~sh
python -I -B verify_inner4_profiles.py
python -I -B verify_inner4_g.py
python -I -B verify_inner4.py
~~~

The profile step replaces the local integer table. The cubic step checks all 240 cells. The final step uses 230 of them, beginning at 5.092, verifies the graph bounds and all the positive denominators, and evaluates (R4). The [recorded output](verify_inner4-output.txt) gives the number of cells in each row and the largest left side in units of $10^{-5}$ with upward rounding. The five bounds are $0.84423$, $0.93156$, $0.95299$, $0.94769$, and $0.98145$.

---

<a id="part-26"></a>

## 26. Real shifts, heat projections and phase control at a possible contact

Zongzheng Zhang, Tsinghua University  
Research supplement for [PC-90962](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605)

For a bounded open convex planar section of area $\pi$ let $Q$ denote the integral of the weak zero-trace solution of $(-\Delta+i\omega)u=1$, and $Q_B$ the corresponding value for the unit disk. Write
$$
 k=\sqrt\omega,\quad q=1/k,\quad r=P/(2\pi)=1+d,\quad t=rq,\quad
 F=i\omega Q/\pi,\qquad B(k)=|F_B(k)|.
$$

**Theorem.** If $\Omega$ is a nondisk and $|Q|\ge |Q_B|$, then $26<\omega<484$. In each closed band below, $k^2d<D$ is necessary. At a shared endpoint use either bound.

| $k$ | $D$ | $k$ | $D$ |
|---|---:|---|---:|
| $[5.09,5.14]$ | 0.90 | $[5.14,5.30]$ | 0.87 |
| $[5.30,5.40]$ | 0.84 | $[5.40,5.50]$ | 0.81 |
| $[5.50,5.65]$ | 0.78 | $[5.65,5.85]$ | 0.75 |
| $[5.85,5.925]$ | 0.72 | $[5.925,6.05]$ | 0.69 |
| $[6.05,6.60]$ | 0.66 | $[6.60,9.40]$ | 0.68 |
| $[9.40,10]$ | 0.71 | $[10,12]$ | 0.68 |
| $[12,16]$ | 0.57 | $[16,21]$ | 0.51 |
| $[21,25.5]$ | 0.465 | $[25.5,33.5]$ | 0.575 |

A further necessary condition is
$$
 -1.38 < v := \frac{\operatorname{Im} F-\sqrt2\,t}{t^2} < -0.70 .
 \tag{S1}
$$
At equality of the moduli this implies $|\arg F-\arg F_B|<0.034$ radians. The arguments lie in the first quadrant. No boundary smoothness is required.

### 1. Two-sided real tests

Use the spectral probability of [the two-time heat estimate](outer3.md). Each real normalized Dirichlet eigenfunction $\varphi$ with eigenvalue $\lambda$ carries weight $(\int\varphi)^2/\pi$. With $y=q^2\lambda$,
$$
 F=\mathbb E\frac{1+iy}{1+y^2},\qquad
 R_s=\mathbb E\frac{s}{s+y}\quad(s>0).
$$
The real number $R_s$ is the supremum of
$$
 \pi^{-1}\int_\Omega(2f-f^2-q^2|\nabla f|^2/s)
$$
over real $H^1_0$ functions. Nonnegative functions suffice by taking the positive part. Schwarz rearrangement preserves both integrals of $f$ and $f^2$ and decreases the gradient cost by Pólya–Szegő. Hence
$$
 R_s\le R_{s,B}(q)=1-\frac{2I_1(\sqrt s/q)}{(\sqrt s/q)\,I_0(\sqrt s/q)} .
 \tag{S2}
$$
The expression on the right follows by solving the radial equation. It is convex as a function of $q^2$ by its positive spectral expansion.

For the complementary inequality put $\xi(x)=|\{z\in\Omega:\operatorname{dist}(z,\partial\Omega)>\operatorname{dist}(x,\partial\Omega)\}|/\pi$. This variable is uniform on $[0,1]$ under normalized area. The inner-parallel argument of [the real-shift note](contact.md), §1, gives for smooth $g$ with $g(1)=0$
$$
 \pi^{-1}\int_\Omega|\nabla g(\xi)|^2\le
        4\int_0^1 (\xi+r^2-1)g'(\xi)^2\,d\xi .
$$
Fix an arbitrary $k_0>0$, $w=k_0\sqrt s$, $m=I_1(w)/I_0(w)$ and use
$$
 g(\xi)=1-\frac{I_0(w\sqrt{\xi})}{I_0(w)},\quad
 H=1-2m/w,\quad A=m^2-H,\quad C=1-m^2-I_0(w)^{-2}.
$$
The trial is smooth at zero by the even power series. Then
$$
 R_s\ge m^2-k_0^2[(A-C)q^2+Ct^2].
 \tag{S3}
$$
Indeed the normalized gradient cost on the unit disk at $q_0=1/k_0$ is $4\int \xi g'^2/w^2=A$ and the trial value is $H$. The cost identity follows by differentiating (S2)'s disk response in $q^2$ at $q_0^2$ and multiplying by $-q_0^2$. The derivative keeps the trial fixed because the first variation in the trial vanishes. The maximizer is a differentiable family by its explicit formula, and $m'=1-m^2-m/w$. The additional cost is given by
$$
 \frac4{w^2}\int_0^1 g'^2\,d\xi
  =\frac2{I_0(w)^2}\int_0^w\frac{I_1(x)^2}{x}\,dx=C,
$$
since $(I_0^2-I_1^2)'=2I_1^2/x$. Substitution at the actual $q$ and $(r^2-1)q^2=t^2-q^2$ prove (S3). The same scalar spectral inequality works over many frequencies while $k_0$ may be chosen afresh on every parameter cell.

### 2. A convex bound for the disk

Use a tangent lower bound for $B^2$. For independent disk eigenvalues $\lambda,\gamma$ sampled with the spectral weights,
$$
 B^2=\mathbb E\frac{2\lambda}{(\lambda+\gamma)(1+\lambda^2 q^4)}.
$$
This follows by symmetrizing the product of the two complex resolvents, as in [the coupling proof](coupling.md) §2. It gives convexity in $q^4$. On the positive axis the series in [§10 of the global proof](global.md) gives
$$
 B(k_0)^2=\mathbb E_* b_j,\qquad
 b_j=j/(j+1),\qquad
 w_j=\frac{(k_0^4/16)^j}{(j!)^2(2j)!}.
$$
Here the expectation uses weights $w_j/\sum w_j$. Thus, with
$V_*=\mathbb E_*j-\mathbb E_*b_j-(\mathbb E_*j)(\mathbb E_*b_j)$,
$$
 B(k)^2\ge\mathbb E_* b_j+V_*-V_* k_0^4 q^4 . \tag{S4}
$$
In fact $V_*=\operatorname{Cov}_*(j,b_j)$ since $jb_j=j-b_j$. It is the derivative of the ratio with respect to $\log(k_0^4)$.

### 3. Verification for every spectral argument

The [integer and rational verifier](verify_outer4.py) uses
$$
 \frac{1+\alpha y}{1+y^2}\le c+\sum w_i f_i(y),\qquad
      -1\le\alpha\le0.99,\quad w_i>0 .
 \tag{S5}
$$
The real-shift kernels $-s/(s+y)$ and $s/(s+y)$ have codes 6 and 7 respectively. The other six kernels and their bounds are exactly (OT3)–(OT4) and §§2–4 of [the two-time heat proof](outer3.md). In particular the two-time estimates use monotonicity of the second derivative of an erosion area up to extinction and a tail allowance after extinction.

All data are integers. A band $[a,b,D,\text{rows}]$ uses thousandths for the $k$ endpoints and the threshold on $k^2d$. Each row gives the $v$ endpoints in thousandths, $\alpha,c$ in units $10^{-11}$ and the terms $[j,p,a',w]$. For types 0–5 the parameters $p,a'$ use hundredths. For types 6 and 7 take $s=p/100$ and $a'=0$. Weights use units $10^{-11}$. In the left and right lists add $0.0025/(a/1000)^2$ to $c$, rounded up to these units. In the low, high and end lists add $0.00012/(a/1000)^2$ the same way. These fixed allowances are included in both the scalar inequality and the expectation test.

By Faber–Krahn it suffices to verify (S5) from $5.78/(b/1000)^2$, rounded down to a multiple of $2^{-34}$, to infinity. The cubic Hermite enclosure in §3 of the two-time proof applies with the following changes.

- The rational projection has absolute fourth derivative at most $34/\max(1,y^5)$ since $24\sqrt2<34$.
- Each real-shift term contributes at most $24w_i s/(s+y)^5$. Its value and derivative use rational evaluations rounded outward on the integer scale $10^{15}$.
- For $y\ge2^{20}$ one has $(1+\alpha y)/(1+y^2)\le1/y$ since $\alpha\le0.99$. The real-shift tails cost at most $2^{-20}\sum w_i s_i$ over those types.

### 4. All frequencies, perimeters and angular projections

On a cell $l\le q\le h$ the expectation of the right side of (S5) is at most
$$
 L_0=C_0+B_1t+E q^2+G t^2.
$$
Use the heat bounds in §4 of the two-time proof, with all positive tails taken at the largest $q$. For code 6 use (S3) with $k_0$ the midpoint of the corresponding $k$ interval. For code 7 take the chord of (S2) over $[l^2,h^2]$ in $q^2$. In the negative real test evaluate $-m^2$ and $A$ upward, and use the same upper estimate of $C$ in both terms of $C(t^2-q^2)$ since $t\ge q$. Round the resulting coefficients upward. Disk evaluations use the positive series with integer scale $10^{28}$. For the real test put $x=k_0^2s/4$ and use weights $x^j/(j!)^2$, whose sum is $I_0(w)$ and whose normalized first moment is $wm/2$. The two series have decreasing successive ratios. When the last upper term is one unit and the ratio is at most $1/2$, the sums of the subsequent weights and their first moments are bounded by one unit and $j+2$ units, respectively. These bounds also cover the weighted sum with factors $b_j$.

Write $J=\sqrt2 t+v t^2$. For a feasible point $L_0-\alpha J\ge\operatorname{Re}F>0$. Thus
$$
 |F|^2\le (L_0-\alpha J)^2+J^2.
$$
In the first square replace $\sqrt2$ by a lower bound when $\alpha\ge0$ and an upper bound otherwise. In $J^2$ use an upper bound. The replacements increase both coordinates at every feasible point. As the squared norm of an affine function of $v$, the resulting expression is convex in $v$ and needs checking only at the two endpoints of the row.

For each such endpoint the vector is quadratic in $t$. Use $t_0=q+Dq^3$, where $D$ is now the unscaled threshold, and $t_1=Rq$ for the perimeter bound $R$ below. Under the contradiction hypothesis $k^2d\ge D$, we have $t=(1+d)q\ge q+Dq^3$, hence $t_0\le t\le t_1$. In the quadratic Bernstein basis the control vectors are obtained by replacing $t$ with $(t_i+t_j)/2$ and $t^2$ with $t_i t_j$ for $(i,j)=(0,0),(0,1),(1,1)$. The vector for every intermediate $t$ is a convex combination of these three vectors with weights $(1-u)^2,2u(1-u),u^2$ where $u=(t-t_0)/(t_1-t_0)$. The equal-endpoint case is immediate. Thus each control vector need only have squared norm less than (S4). This also handles negative slopes.

For each vector, the gap is a polynomial of degree at most twelve in $q$. After substituting $q=l+(h-l)z$ the constant plus all negative nonconstant coefficients is a lower bound on $0\le z\le1$. If necessary the code bisects the $k$ interval and reevaluates every bound. Every comparison requires a strictly positive gap.

### 5. Order of use and phase

We can assume $r<1.04$ by [the perimeter test](contact.md), $k^2d<1.365$ by (OT1) of [the two-time heat proof](outer3.md), and $|v|\le2.829$ by the second bound in (OP2) of [the distance proof](outer2.md). This specific bound holds at all $k>0$ by [the inner parallel proof, §1](innerband.md) and [the heat proof, §11](global.md). On each band starting at $k_*=a/1000$, the upper bound is $R=1+\min(0.04,M/k_*^2)$. The parameter $M$ and the number of accepted cells in the [recorded run](verify_outer4-output.txt) are as follows.

| List | $k$ | $v$ | $M$ | Spectral cells | Parameter cells |
|---|---|---|---:|---:|---:|
| [Base](outer4.json) | $[5.09,25.5]$ | $[-2.829,2.829]$ | 1.365 | 164338 | 229 |
| [End](outer4_end.json) | $[25.5,33.5]$ | $[-2.829,2.829]$ | 1.10 | 33760 | 60 |
| [Left](outer4_left.json) | $[5.09,25.5]$ | $[-2.829,-1.38]$ | 1.02 | 37503 | 25 |
| [Right](outer4_right.json) | $[5.09,25.5]$ | $[-0.70,2.829]$ | 1.02 | 17010 | 35 |
| [Low](outer4_low.json) | $[5.09,12]$ | $[-1.38,-0.70]$ | 1.02 | 62823 | 98 |
| [High](outer4_high.json) | $[12,25.5]$ | $[-1.38,-0.70]$ | 1.02 | 49858 | 95 |

The base list gives $k^2d<1.02$ throughout its range. The end list uses the prior $1.10$ bound from (OT2) independently. The left and right lists apply with $D=0$ and give (S1) on the base range. The low and high lists now complete the table. For $22\le k\le25.5$ the table gives $d<0.465/22^2<0.001$. For $25.5\le k\le33.5$ it gives $d<0.575/25.5^2<0.001$. Both are excluded by [the cubic comparison](triples.md), which also excludes all $\omega\ge1100$. The [low-frequency estimate](mixed3.md) excludes $\omega\le26$. Since $5.09^2<26$ and $33.5^2>1100$, this proves the frequency assertion. These uses of earlier results do not require any of the new certificates.

For the phase put $z=k e^{i\pi/4}$ and $W=z I_1(z)/I_0(z)-z+1/2$. The [disk calculation](innerband.md) gives
$$
 kW'=-(2z-1+W)W-\tfrac14,\qquad F_B=(1-1/z)^2-2W/z^2 .
$$
The verifier checks $|W|<0.28/k$ at $k=5.09$ with the series through order 25 and a geometric tail, using the procedure of (IB2). The barrier holds for all larger $k$ since $0.28(\sqrt2-2/k-0.28/k^2)>1/4$. Hence $\operatorname{Re}F_B>0.717$ and $|\operatorname{Im}F_B-\sqrt2 q+q^2|<0.56 q^3$.

Set $D=0.90$. Now $q\le t\le q+Dq^3$ at any remaining contact. The functions $\sqrt2 t-1.38t^2$ and $\sqrt2 t-0.70t^2$ increase over that range because $t<0.205$. Thus (S1) gives
$$
 -(.38+.56q)q^2\le \operatorname{Im}F-\operatorname{Im}F_B
 \le (.30+(\sqrt2D+.56)q-1.40Dq^2)q^2 .
$$
Both absolute bounds are below $0.0237$, and both imaginary parts are below $\sqrt2q$. At equality of moduli,
$$
 (\operatorname{Re}F)^2>0.717^2-2\sqrt2 q\cdot0.0237>0.70^2.
$$
Apply the mean value theorem to the sine between the two arguments, on the same circle. Their difference is bounded by $0.0237/0.70<0.034$.

### Reproduction

With Python 3.10 or later and assertions enabled, run from the directory containing the six data files and [the integer exponential bounds](verify_stronger.py).

~~~sh
python -I -B verify_outer4.py
~~~

No floating-point optimization enters the proof. The optional candidate searches use NumPy and SciPy. The proof concerns only the ranges and necessary conditions stated here.
