# Trial-weighted gap cuts and a Fourier estimate at a peak

**Theorem.** At every $N\ge38\,000$ the global critical squared stiffness equals $b_N$, and the only minimizer at this value is the straight chain, up to relabeling. The argument allows full axial relaxation, ties in the axial coordinates, and arbitrary transverse dimension. The [weighted extension](advance18.md) covers $30000\le N\le38000$ and extends the partial result to every $N\ge30000$. The estimates in this file assume $N\ge38000$.

Use the notation and identities of [energy](energy.md) and [geometry](geometry.md). The six-site inequality is proved in [the window proof](unified9_window.md) and [its transport](transport.md). The final local estimate uses [the stress inequality](stress.md). All decimal bounds are rational. See [the verification map](README.md) for the exact scope of each check.

The central cut estimate gives $n<.00236$ and $H>63$ throughout. For $N\le100000$ we also have $H_N<13$.

The checker uses $\log(38\,000)<10.55$, $\log(100\,000)<11.6$ and monotonicity.

## 1. Using the trial distribution in the gap equations

Let $L_j$ be the reference gap length (in units $d$) at outward layer $j$ starting at zero. There are $c=1$ or $2$ central gaps. From [geometry, §1](geometry.md) the lengths increase strictly outwards and
$$
 v_j=1-L_j^{-3}\le .75 d^3 j(j+1)
$$
with $v_j=1$ at missing layers. Thus $L_j\le1.008$ through $\lfloor10H\rfloor$. Write $b=1.008$. Summing the first $j$ cuts and keeping only nearest pairs crossing the cuts on each side gives
$$
 L_j-1\le (b^4/4)d^3j(j+1)<.26d^3j(j+1)\qquad (1\le j\le10H).
$$

Consider the alternating sine trial of [geometry, §3](geometry.md), centered on one minimum gap with $B=\lfloor1.9H\rfloor+1/2$, so $1.892H\le B\le1.908H$. At the half-integers $|x|<B$ its unsigned values are $y_x=B^{-1/2}\cos(\pi x/(2B))$ and they vanish elsewhere. Thus $y_x^2$ define a probability on $x$ with second moment less than $.132 B^2$ and mean absolute value less than $.364 B$. Fix a rank $k\le7H$ and put $j=|x|+k-1/2$. Every gap on a rank-$k$ edge from $x$ is in a layer at most $j$, also when there are two central gaps.

For integers $s\ge k$ use $W_s=\Pr(j\ge s)$. Extend to $s<k$ by $W_s=1+2(k-s)/B$. These weights form a nonnegative convex sequence on the positive integers: the probability mass at $j$ decreases from its maximum at $k$, bounded by $2/B$. In particular
$$
 \sum_{s\ge1}(L_s-L_{s-1})W_s\ge\mathbb E(L_j-1),
 \qquad
 \sum_{s\ge1}2sW_s\le .132B^2+.728Bk+k^2+2k^3/(3B).
$$
For the second estimate, the true tails give $\mathbb E[j(j+1)]$ and extension costs $4\sum_{s<k}s(k-s)/B$.

In the central cut at layer $r$ multiply the gap-equation sum by $W_{r+1}$ and add over $r\ge0$. The upper bound on the sum is
$b d^3\sum_{s\ge1}2sW_s$. Keep pairs on each side of layer separation $a=1,\ldots,24$, with coefficient at least $2/(ba)^3$. The bound on $L$ applies because $B+7H+24\le10H$. A pair from layer $i$ to $i+a$ contributes for cuts $r=i,\ldots,i+a-1$. For each increment $L_s-L_{s-1}$ with $s\ge a$ the weight sum over the pairs crossing this increment is
$$
 \sum_{i=s-a}^{s-1}\sum_{r=i}^{i+a-1}W_{r+1}\ \ge\ a^2 W_s,
$$
by convexity since the average index is $s$. Only increments with $W_s>0$ need be kept. The two sides use distinct pairs even when the central gap is shared. At separation $a$ the omitted increments $s<a$ cost at most $W_1(L_{a-1}-1)$ in the weighted increment sum. Consequently, with $h_{24}=\sum_{a=1}^{24}1/a$, $A=.26/h_{24}$, $C=24\cdot23 A/2$,
$$
 \mathbb E(L_j-1)\le d^3\left[
 A\left(.132B^2+.728Bk+k^2+\frac{2k^3}{3B}\right)+C(1+2k/B)
 \right].                                                        \tag{1}
$$

### Resulting spectral loss

Let $\delta=M-b_Nd^3$, $M=(7/2)\zeta(3)$, and $t=(\pi/(2B))^2$. By the variational definition of $b_N$, $\delta$ is the minimum over unit vectors of $M-\sum_{i,k}^\prime |v_{ik}|^2/D_{ik}^3$, so the trial supplies an upper bound. We use $0\le k^{-3}-D^{-3}\le3(D-k)/k^4$ for $D\ge k$. Use the uniform-lattice bound $.694t+(1.46/16)(t^2+2t/B)$ of [geometry, §3](geometry.md). For odd ranks $k\le7H$, the inverse-cube loss is at most $3(L_j-1)/k^3$ from either endpoint. Bounding the squared difference by twice the sum of squared endpoints gives an additional cost at most $12\mathbb E(L_j-1)/k^3$. Sum using (1), $\sum_{\rm odd}k^{-3}<1.053$, $\sum_{\rm odd} k^{-2}<1.234$, the harmonic bound $1+\log(7H)$ and at most $7H$ ranks.

For each even $k\le7H$ the sum of squared trial differences is at most $k^2t$ by telescoping the unsigned envelope as in [the trial identities](geometry.md). The maximum inverse-cube loss on a relevant edge is at most $3(.26)d^3(B+k+1)^2/k^3$. Use $\sum_{\rm even}1/k\le(1+\log(7H))/2$, $\sum_{\rm even}1\le7H/2$ and $\sum_{\rm even}k\le(7H+2)^2/4$ in this range. Ranks beyond $7H$ have disjoint supported endpoints and cost at most $1/(6.9H)^2$ by the integral tail, including absent edges. After multiplication by $H^2$, the harmonic terms contain $(1+\log(7H))/H^2$ or a higher inverse power, decreasing and bounded by replacing the logarithmic factor by 13 and $H$ by 63. All sums with weights $W_s$ omit zero weights. The checker bounds the total multiplied by $H^2$ at $H=63$, using the indicated extremes of $B/H$ in each term. It gives
$$
              0\le\delta <1.04/H^2 < .000263,\qquad
                  \delta\sqrt{1.21H^2}<.0183 .                   \tag{2}
$$

## 2. Reference geometry and pressure

First take $38000\le N\le100000$. In the [first-failure argument](geometry.md) use $J_0=1.85$, $m=160$ and
$$
 v_j\le f_*(j/H^2),\qquad f_*(x)=.1405[(x+.0406)^2+.00083],
                        \quad j\le1.85H^2 .
$$
Indeed $B_0=1.5(J_0+161/63^2)$ bounds the successive increments times $H^2$ through a putative first failure plus 160 layers. There $v\le f_*(J_0)+161 B_0/63^2<1-B_0/7.6$, which also guarantees existence. Thus the ratio of cubed lengths for a separation $k\le160$ is at least $1-7.6k/H^2$. Divide cuts by their boundary length exactly as in that proof. The resulting coefficient is bounded by
$$
 \frac{.75}{\sum_{k=1}^{160} 1/k-7.6(160)/H^2}<.1405.
$$
The shift $161/H^2$ and the extra term $160(161)/(2H^4)$ are at most $.0406$ and $.00083$ respectively. This excludes the failure.

Use the tent test from that proof. The table means $l_i<1+10^{-6}u$ implies $|i-N/2|\le R H^2$. Here $tH^2$ is the chosen inner radius.

| $u$ | $R$ | $t$ |
|---:|---:|---:|
|30|.60|.157|
|110|.80|.24|
|180|.92|.286|
|235|.99|.312|
|280|1.04|.329|
|390|1.16|.370|
|480|1.25|.399|
|600|1.36|.432|
|780|1.50|.472|
|1000|1.65|.513|
|1240|1.80|.551|
|1800|2.32|.652|
|3000|2.60|.868|
|5000|3.10|1.1|

For clarity, the normalized interior cost at a putative violation is at most $52\cdot10^{-6}u/[t(t-63^{-2})]$, using the harmonic bound 13. For $R>J_0$ add $2/(R-t)^2$. For $R\le J_0$ add $(J_0-t)^{-2}+(J_0+t)^{-2}$ and
$$
 2(.005+63^{-2})\sum_{(a,b]} E_b [(a-t)^{-3}+(a+t)^{-3}],
$$
using the intervals of width $.005$ subdividing $(R,J_0]$ and $E_b$ rounded up to a multiple of $.00001$ from $(1-f_*(b))^{-1/3}-1$. Each of the fourteen upper sums is below one. Hence the set $\mathcal A$ of six-site translates meeting any gap shorter than $1.00003$ has at most $K_0=1.21H^2$ elements. The number of sites with a right gap shorter than $1.001$ is at most $3.31H^2$. The additive slacks exceed twenty sites.

### Transfer across the reference windows

Group a window by $\ell$, its smallest reference length, using each table row as a strict upper cutoff, then $1.03$, then $1.42$. Equality starts the next group. In the first fourteen ranges the bound on $d^3(c+2a+6)$ from the four-cut calculation of [geometry, §1](geometry.md) is
$$
 n_1=(2R+8/63^2)/63^2
$$
for the shortest layer $a$, by its coordinate bound. Through layer $a+36$ the analogous bound is $n_2=(2R+74/63^2)/63^2$. For the extra range up to $1.03$ take both $n_1,n_2$ equal to $.00236$. With $l_{\rm top}$ the range's upper cutoff, set $L=1.01$ through row 1000, $L=1.021$ through row 5000 and $L=1.06$ through $1.03$. We have
$$
 l_{\rm top}^{-3}-.75(36)n_2>L^{-3}.
$$
Thus every gap through layer $a+36$ is at most $L$. When $a\ge32$ the rank-32 calculation gives $L_{a+4}-L_a\le e=2n_1 L^4/4.74$. When $a<32$ the simpler nearest estimate with $80d^3$ bounds the ratio by $1+e_0$ with $e_0=.00018$. Up to $1.42$ in the final range use $e=.007$ by the bound $(1-3n\ell^3)^{-1/3}$ directly. All finite windows in these ranges therefore have maximum-to-minimum ratio at most $1+\max(e,e_0)$, with no missing gaps.

In the [clipped transfer](transport.md) use weight comparison constant $1.428$ for the relative tolerance $.007$. The checker verifies all five comparisons and $.35(1.428)<.5$. This change concerns the weight comparison only. Use the interpolation to tolerance $e_0$ (zero excesses allowed), with $C=4.025$. The formula
$$
 A=(1-C e_0)a-C e_0 c'\cdot57,\qquad B'=(1-C e_0)b'-C e_0(4.2)
$$
for the three earlier rows $(a,b',c')=(.2,.052,2.2),(.17,.0565,2.2),(.2,.052,.26)$ gives, rounding down, lower functions $h_{A,B'}(U)=\min(AU^2,B'U)$ with pairs
$$
 (.108,.048),\qquad(.079,.053),\qquad
                 (.189,.048)\quad\text{if }p=\max_i |Y_i|^2\le.06 .
$$
Only the third pair has the peak restriction. The reduced transverse coordinates are held fixed. As in [the scale calculation](transport.md), after restoring scale any additional interpolation length and the scale gain give a net bonus of at least
$$
       [1.76(1-\ell^{-3})-4.025(4.2+.054)(e-e_0)_+]U .
$$
The first range has $e\le e_0$. For all others the bracket evaluated at the lower endpoint exceeds $\delta/2$ by (2) and the checker. At $\ell\ge1.42$ the direct linear comparison applies with this bonus $\delta U/2$, including truncated windows.

### Extending the estimates to all larger sizes

Here and below $K_0,K_1$ are upper bounds on the number of active windows and of sites with right gap shorter than $1.001$, respectively. Only windows meeting a site count. For the range just proved take $K_1=3.31H^2$. We need only
$$
 \delta\sqrt{K_0}<.0183,\qquad\delta\sqrt{K_1}<.0301,
$$
and the three lower functions above with the additional $\delta U/2$ outside $\mathcal A$.

* For $100000\le N\le500000$ we have $n<.00098$, $H>100$ and $H_N<15$. The elementary tent inequality in [geometry](geometry.md) with $(u,R,t)=(30,1.52,.18),(1500,2,.5)$ gives normalized upper sums below $.959,.965$. Hence we may use $K_0=3.05H^2$, $K_1=4.01H^2$, keeping the same definition of $\mathcal A$. Through cutoff $1.0015$ use $R=2$, $100$ in place of $63$ in $n_1,n_2$, and $L=1.01$. Then $e<e_0$. Through cutoff $1.03$ use $n_1=n_2=.00098$ and $L=1.06$, giving $e<.000523$. In each case the same comparison with $L^{-3}$ holds. The bonus bracket at lower endpoints $1.00003$ and $1.0015$ is greater than $.000263/2$.
* For $N\ge500000$ we have $n<.000222$. Take all windows active, $K_0=N+5$, $K_1=N$. Then $\delta\sqrt{N+5}\le1.04\sqrt{n(1+5/N)}<.0183$. Up to cutoff $1.03$ take $n_1=n_2=.000222$, $L=1.06$, yielding $e<e_0$.
* The estimates starting at $1.03$, the small-layer estimate and the direct comparison for truncated windows apply unchanged. The [extra arithmetic checks](large_check.py) verify the transitions. This proves the common bounds for every $N\ge38000$.

## 3. A peak estimate from the whole Fourier residual

Use the spectral calculation in [energy, §3](energy.md) with $X_i=(-1)^i Y_i$ in this section only, extended by zero. Put $x=(1-\cos u)/2$, where $u$ is Fourier frequency for $X$. Let $\mathcal R$ denote the residual quadratic form left by that Fourier calculation in the energy (including its factor $1/2$), after replacing the tail by all zero-extended transverse differences with rank distances. With $T_k$ the Chebyshev polynomial and $a_j$ the positive coefficients of $F$ in that calculation, its multiplier is bounded below by $xP(x)$ where
$$
  2xP(x)=\sum_{j=1}^{110}\underline a_j x^j-
 2\sum_{k=1}^5\left(\frac{(-1)^{k+1}}{k^3}
   -.007\mathbf1_{k=1}-.0045\mathbf1_{k=5}\right)(1-T_k(1-2x)).
$$
The rational lower coefficients $\underline a_j$ use the same twenty-term lower series for $\log 2$ and recurrence. We retain this multiplier instead of using only the smallest value of $P$.

Take $c_1,c_2,c_3,c_4=.5,.3,.15,.05$ respectively, so
$$
 1-\sum_j c_j\cos(ju)=xQ(x),\qquad
 Q(x)=7.7-17.6x+17.6x^2-6.4x^3 .
$$
Fourier inversion and Cauchy–Schwarz with measure $du/(2\pi)$ give, at any site taken as zero,
$$
 \left|X_0-\tfrac12\sum_{j=1}^4c_j(X_j+X_{-j})\right|^2
       \le\mathcal R \cdot\frac1\pi\int_0^\pi \frac{xQ(x)^2}{P(x)}\,du
       \le 170\,\mathcal R.                                      \tag{3}
$$
The vector version follows by summing scalar estimates. The zero of the multiplier at $u=0$ is removable in the integral.

Here are details of the integer upper quadrature in the checker. Substitute $t=\tan(u/2)$ on $[0,\pi/2]$ and $t=\cot(u/2)$ on the other half. Then $x=t^2/(1+t^2)$ or $1/(1+t^2)$, respectively, and the measure is $2\,dt/(\pi(1+t^2))$ on $[0,1]$ for each. Use 4096 equal subintervals and $\pi>3.14$. Round the coefficients of $P$ and each Horner step down on the $10^{-18}$ grid at both $x$ endpoints of every panel. The absolute coefficient bound for $P''$ is below 140, so the smaller endpoint bound minus $18(\Delta x)^2$ bounds $P$ below throughout, by the linear interpolation remainder. The subtraction is rounded outward and every lower bound is positive. Use the upper $x$ for the numerator's first factor, the smaller $x$ for $Q$ (positive and decreasing by its derivative), and the smaller $t$ for $1+t^2$. Round each panel up to a multiple of $10^{-6}$ before applying the outer factor $2/3.14$. The integer calculation bounds the integral by $.001\cdot163305<170$.

## 4. Excluding large and moderate peaks

Suppose the competitor has energy at most the straight equilibrium. Let $w_i=|Y_i|^2$, $W=\sum w_i^2$, $p=\max w_i$. With the site weights $f_i$ of the six-site inequality, $U$ is their weighted average of $w$ in a window. Summing §2 over translates, using (1) of [energy](energy.md) and dropping its nonnegative axial square, yields
$$
 \sum_{\rm windows}h_{A,B'}(U)-\sum_i\min(.007w_i^2,.05 w_i)+\mathcal R
                   \le \frac\delta2\sum_{\mathcal A} U .          \tag{4}
$$
We have used the tail bound from [energy, §1](energy.md) and the fact that windows outside $\mathcal A$ refund their share of the spectral loss. Write $g_j=\sum_i f_i f_{i+j}$ for $0\le j\le5$ using zero extension of the six weights, with $g_0>.2079$.

### Large sites

Take $(A,B')=(.079,.053)$. Split off individually all sites with $w_i\ge.25$ from each window, using superadditivity of $h$ since $h(U)/U$ is nondecreasing. For the remaining contributions $V$ in each window, $V\le.25$ so the sum of $h(V)$ minus their tail costs is at least $.0453\sum V^2$, since $\sum V^2\ge g_0\sum_{w_i<.25}w_i^2$. Completing squares against the right side of (4) for these sites costs at most $D^2/(16\cdot.0453)$ with $D=.0183$ by §2.

A single large site $w=w_i$ has net cost at least
$$
 w\left[\sum_j f_j\min(.079 f_jw,.053)-
                     \min(.007w,.05)-\delta/2\right].
$$
This exceeds that subsidy by checking $w=.25,.5,50/7$. Indeed on each of the two intervening intervals the bracket is concave and hence bounded below by the line interpolating its endpoint values. The product of $w$ with that positive line has minimum at an endpoint, by monotonicity for nonnegative slope and concavity for negative slope. Beyond $50/7$ the bracket is nondecreasing. Thus $p<.25$.

### Moderate sites

Now the tail costs in (4) may be replaced by $.0009 W$ as in [energy, §1](energy.md). First take $A=.108$, then, once $p<.06$ is proved, $A=.189$. Both pairs have $A/4<.048$, so every window is in the quadratic range. Locate a peak at zero, shifting the index origin. Remove its contribution from each $U$, obtaining $V$, and set $Z=\sum_{\mathcal A} V$. The exact expansion is
$$
 \sum U^2=S+2p\sum_{j=1}^5 g_j (w_j+w_{-j}),\qquad
 S=g_0p^2+\sum V^2\ge g_0 W,\qquad S\ge g_0p^2+Z^2/K_0 .
$$
Thus with $\alpha=A-.0009/g_0$, completing the square in $Z$ gives
$$
 \alpha g_0p^2+2Ap\sum_{j=1}^4g_j(w_j+w_{-j})+\mathcal R
           \le\delta p/2+D^2/(16\alpha).
$$
By (3) and a second weighted Cauchy–Schwarz,
$$
 \sqrt p\le\sqrt{170\mathcal R}+
        \tfrac12\sum_{j=1}^4c_j(\sqrt{w_j}+\sqrt{w_{-j}}),\qquad
 \mathcal R+2Ap\sum_{j=1}^4g_j(w_j+w_{-j})
        \ge\frac{p}{170+\sum_{j=1}^4 c_j^2/(4A p g_j)}
$$
when $p>0$. For each $(A,p_0)=(.108,.06),(.189,.03)$ the checker verifies
$$
 \left(\alpha g_0p_0+\frac{1}{170+\sum_{j=1}^4 c_j^2/(4A p_0 g_j)}
                    -\delta/2\right)p_0>D^2/(16\alpha).
$$
The bracket is increasing in the tested peak. These two exclusions in order prove $p<.03$.

## 5. Moving an even-rank loss to the difference term

Use [the four-rank stress proof](stress.md) with $E_1=.214$ as verified for $p\le.03$ in [the scalar bound](stress.md). Now the bound on consecutive variation of $1-l_i^{-3}$ is $\eta=.00178$. The same positive $a_k$ satisfy $\sum a_k-.214-3\eta A>.035$ in that proof's notation. In bounding the $E_k$ terms, separate $k=2$. With $D_*=\sum_i |Y_i+Y_{i+1}|^2$,
$$
 \frac{.26}{2^5}\sum_i |Y_{i+2}-Y_i|^4
 \le\frac{.26}{2^5}\,4p\,(4D_*)=.13pD_*.
$$
Indeed the norm squared on that edge is at most $4p$, and the sum of these squared differences is at most $4D_*$ by telescoping with alternating signs. Using $\sum_{k\ge2} k^{-5}<.037$ from [the stress check](uniform13_check.py), the coefficient before $W$ is at least
$16(.035-.75b_3/27-.26(.037-1/32))>.32$. The extra $.13$ in the difference cost still gives a total coefficient below $15.7$ on $p\mathcal D$, by the checker. Here
$\mathcal D=\Gamma+\delta\sum_iw_i\ge .69D_*+\sum_i(1-l_i^{-3})|Y_i-Y_{i+1}|^2$,
with $\Gamma$ the nonnegative exact transverse deficit and the missing gaps infinite. This gives
$$
 d(V_{b_N}-E_0)\ge\tfrac12\Gamma+.32W-15.7p\mathcal D .
$$

Split by the **right** reference gap, now at $1.001$. Put $t_0=.00299<1-1.001^{-3}$. Since $2w_i\le|Y_i-Y_{i+1}|^2+|Y_i+Y_{i+1}|^2$, sites with a longer or equal gap contribute at most $\mathcal D/(2t_0)$ to $\sum w_i$. Among the remaining at most $K_1$ sites remove any selected global peak before applying Cauchy, so their contribution to $p\sum w_i$ is at most $p^2+\sqrt{K_1}p\sqrt{W-p^2}\le(1+\sqrt{K_1}/2)W$, also when the peak was elsewhere. Therefore for $C_0=15.7/(1-\delta/(2t_0))$,
$$
 d(V_{b_N}-E_0)
 \ge(\tfrac12-C_0p)\Gamma+
   [.32-C_0(\delta+\delta\sqrt{K_1}/2)]W .
$$
Both coefficients are positive by (2), $p<.03$ and $\delta\sqrt{K_1}<.0301$. Hence $W=0$, and strict axial convexity gives the straight equilibrium. Larger stiffness only increases transverse energy and smaller stiffness gives negative second variation in a top transverse mode, as required by the [original question](problem.json).
