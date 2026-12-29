# Every summable positive support is identifiable

For [PC-91294](https://openrsi.foundation/openrsi-physics/commons/p/PC-091294/), take the exact interval scan and the even probability laws of [Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/11318). For one channel put
$$
 S(\mu)=\sup\{\sum_{b\in E} b : E\subset (0,1]\cap\operatorname{supp}\mu
                                      \text{ finite}\}.
$$

**Theorem.** If $S(\mu_1)+S(\mu_2)<\infty$, the exact scan determines the unordered pair against all admissible competitors. Equivalently it suffices that $\lim_{y\to\infty}\log |P(iy)|/y$ be finite for the determinant product $P$ fixed by the scan. All shared radii and row offsets can coincide. No minimum gap, frequency counting power law or mass condition is needed.

We use [the matrix lemmas](matrix.md), retaining the labels (5), (6), (9), (12), (13). The equivalence and inheritance by competitors follow from [imaginary-time growth](reduction.md). Every support under this assumption is countable and can accumulate only at zero. Neither nonsummable line spectra nor general continuous measures are covered by this theorem.

## 1. Choosing scales with weighted endpoint control

Assume two decompositions have the same product. The multiset of rows $(b,h_b)$ is the same by [the right-half-plane calculation](rows.md), with $h_b$ as in [the matrix note, (3)](matrix.md). The finite case follows from [the original proposal, §§12–19](https://github.com/DelicateNorman/dead-time-spectrum-pair/blob/4f92c063215b8b2f6ddc10fa30c1de5d82b12442/proof.md), so there is at least one infinite support on each side. Let $n(t)$ count the distinct positive radii $\ge t$ in the union of all four supports. With $x_j=2^{-j}$, put $c_j=x_j(1+n(x_j/2))$. Then $\sum_{j\ge0} c_j<\infty$, by summing the geometric series contributed by each point. Take cuts $t_j\in[x_j,5x_j/4]$ at distance at least $c x_j^2/c_j$ from all positive radii, where $c>0$ is a small absolute constant. This follows by excluding intervals around the $n(x_j/2)$ larger points and using the length of the available interval.

Fix $b$ and a tail cut $\tau=t_{j_0}<b/10$, eventually as small as desired. Fix also a positive integer $J_0$ that can be arbitrarily large. For infinitely many integers $k\to\infty$ one has
$$
     k\left(c_{2k}+
           \sum_{j=0}^{k+J_0}4^{j-k}c_j\right)\longrightarrow0 .       \tag{A}
$$
Indeed the expression inside parentheses is summable in $k$ for fixed $J_0$ by a geometric summation. If there were no such subsequence the harmonic series would converge. Put
$$
                           R=16^k/k .
$$
All estimates in this section are on the chosen sequence. All four tails use the same cuts and lengths.

Use the endpoint convention of [the matrix note, §1](matrix.md). For each restriction, $A_s=(I+G_s)^{-1}$ uses the centered real interval of length $s$, $e_\pm(x)=\exp(\pm i s x/2)$, and $X$ multiplies by frequency. Write
$$
 a(s)=e_+^* A_s e_+,\qquad a_X(s)=e_+^* X A_s X e_+ .
$$
The same values hold at the opposite endpoint. Uniformly for $R/2\le s\le3R$, on *any* restriction,
$$
                          a(s)\le C k\,4^{-k}.                     \tag{B}
$$
To prove it use the log determinant projection estimate of [the row proof, §1](rows.md). Project onto the signed points of magnitude at least $4^{-k}$, together with polynomials through degree $\lceil 20\cdot4^k/k\rceil$ on the remainder. For the small frequencies the Taylor argument has modulus at most $3R4^{-k}/2=3\cdot4^k/(2k)$, giving exponentially small vector error by the factorial remainder. The number of retained large points is $o(4^k/k)$ by (A). Thus the log determinant is at most $C(4^k/k)\log(1+3R)+o(1)\le C'4^k$. Dividing by $s$ gives (B) by the monotonicity of $a$.

On the whole tail we claim the stronger weighted bound
$$
           a_X(s)\le \frac{C}{R}
                  \left(4^{-J_0}+\sum_{j\ge j_0}c_j^2\right)
                       =:\frac{\omega^2}{R},                     \tag{C}
$$
with $C$ independent of $J_0,j_0$ for all sufficiently large $k$ on the chosen sequence. We may take $\omega$ arbitrarily small by first choosing $j_0,J_0$.

Split into positive and negative bands $(t_{j+1},t_j]$ and their negatives for $j_0\le j<k+J_0$, plus the single central band of radius $t_{k+J_0}$. Use the convex hulls of the actual nonempty supports. The gaps between adjacent pieces separated by a cut at index $j$ are at least $c x_j^2/c_j$, whose ratio to $k4^{-k}$ tends to infinity uniformly by (A). This applies also if there are empty bands in between, using any intervening cut. Pieces with at least one nonempty band between them have gap at least $c' 2^{-k-J_0}$, by the width between successive cuts (or across the central band).

For clarity, let $A_i$ be the inverses on the individual pieces and $A_d$ their direct sum. The exact commutator and triangularization estimate [in the matrix note, (6)](matrix.md) applied to $T_i=A_i^{1/2}X_i A_i^{-1/2}$ give
$$
  (\mathrm{gap}_{ij}-2a_i-2a_j)
       \|A_i^{1/2}G_{ij} A_j^{1/2}\|\le 2\sqrt{a_i a_j}.
$$
Indeed the Sylvester difference of the normalized cross block with left coefficient $T_i$ and right coefficient $T_j^*$ is the difference of two normalized endpoint outer products times $-i$. Subtract the midpoints of the hulls and use (6) on the two remaining terms. By (B) the neighboring off-diagonal norms are $o(1)$ uniformly. There are at most two neighbors per piece. The remaining norms sum along each row to $O((k+J_0) k 2^{J_0-k})=o(1)$. Hence $A_d^{1/2}(I+G_s) A_d^{1/2}=I+o(1)$ by the symmetric block row-sum bound, and $A_s\le2A_d$.

For a piece with support of modulus $\le u_i$, (6) gives
$$
  e_{+,i}^* X_i A_i X_i e_{+,i}
       \le (u_i+2a_i)^2 a_i \le 2 u_i^2 a_i+8a_i^3.
$$
The cube terms sum to $o(1/R)$ by (B). On the central piece $u_i^2 a_i\le C4^{-k-J_0} k4^{-k}=C4^{-J_0}/R$. On each finite band use the separation-free bound $a_i\le C m_i^2/s$ for $m_i$ signed points from [the matrix note, (5)](matrix.md). Thus $u_i^2a_i\le C c_j^2/R$. This proves (C), absorbing $o(1/R)$ for each fixed $J_0$.

## 2. Picking a common real center and controlling the strip

Define the bilinear endpoint functions at real length $s$ by
$$
 r=e_+^T A_s e_-=a(s),\qquad
 \sigma=e_+^T A_s e_+,\qquad
 \beta=e_+^T X A_s e_+,\qquad
 S_0=\sigma-r .
$$
Here $\sigma$ is real by reflection. The same formulas with complex length define their analytic continuations wherever the inverse exists. We can choose a real $s_0\in[R,2R]$ simultaneously for the four tails so that
$$
       |\sigma(s_0)|\le C R^{-3/4} k^{1/4},\qquad
       |\beta(s_0)|\le C\omega/R .                              \tag{D}
$$
Translate the interval to $[0,s]$. After translation, $a_X(s)$ is the quadratic form on the **fixed** vector $x$ of the translated inverse, so its negative derivative is the squared modulus of the pairing of $x$ and the forward endpoint with that inverse, namely $|\beta(s)|^2$. The same calculation for the constant vector gives $-a'(s)=|\sigma(s)|^2$. Integrate over $[R,2R]$ and use (B) and (C) at $R$, then Chebyshev for the eight bounds. This explains the need to pick the center rather than assume a pointwise small reflection at every length.

For any fixed $K>0$ and any small $\epsilon>0$, take $\tau$ sufficiently small depending on both. On $|z-s_0|\le K\log R$ the tail determinant is nonzero. With the notation of [the matrix note, (9)](matrix.md), all coefficients of $L_{ac}$ obey $O(R^{-1/2+\epsilon})$, and
$$
             L^0_{ac}(z)=\frac{S_0(z)}{ac}+O(R^{-1+\epsilon})
                           \qquad(a,c>\tau).                      \tag{E}
$$
Constants in the holomorphic estimates may depend on the cut. Here and below $a,c$ as subscripts or in denominators denote positive outer frequencies.

For the details, use the real inverse $A_{s_0}$ and $T=A_{s_0}^{1/2}X A_{s_0}^{-1/2}$. Its norm is at most $\tau+2a(s_0)$ by (6) of the matrix note. For $e_\pm(z)$ the factors from the complex time displacement cost at most $\exp((\tau+2a(s_0))K\log R/2)$ after similarity. Fixed rational multipliers $(a\pm X)^{-1}$ are bounded after the same similarity since $a>\tau$. Hence the endpoint norms after multiplication by $A_{s_0}^{1/2}$, with these factors allowed, are
$$
                  O(R^{-1/4+\epsilon'}),\qquad
                  O(R^{-1/2+\epsilon'})\ \text{with one }X ,
$$
by (B) and (C), choosing $\epsilon'=\epsilon/20$ and then a sufficiently small cut. Integrating the rank-two endpoint derivative along the segment from $s_0$ to $z$ proves the sandwiched Gram perturbation is $o(1)$ in trace norm, so bilinear pairings with $A_z$ cost at most twice the product of the two real-inverse norms. These assertions also apply to finite products of fixed resolvent multipliers.

The identity
$$
 [X,A_z]=i A_z(e_+e_-^T-e_-e_+^T) A_z
$$
allows a factor $X$ to move between the two entries of a pairing. A pairing with at least two factors $X$ is $O(R^{-1+4\epsilon'})$ by putting one on each side. If both start on the same side the commutator error costs $O(R^{-5/4+4\epsilon'})$ since one $X$ remains and there are four endpoint factors. A pairing with just one $X$ and otherwise bare endpoints is $O(R^{-1+\epsilon})$ as well, as follows. For same-end pairings in Hermitian notation, reflection gives $e_+^T (X A_z + A_z X)e_-=0$, so use the commutator, at cost $O(R^{-1+4\epsilon'})$. For $\beta$ differentiate in $z$. Endpoint derivatives insert another $X$ and the inverse derivative inserts two more endpoint factors. The derivative is therefore $O(R^{-1+4\epsilon'})$. Apply (D) and integrate over the logarithmic disk. Reflection handles the other sign. These estimates and the Taylor identity
$$
  (a-X)^{-1}=1/a+X/a^2+X^2(a-X)^{-1}/a^2
$$
and its reflected version give (E).

We will need the following comparison only at $s_0$. For any two tails satisfying
$$
                        \Delta S_0(s_0)=O(R^{-1+\epsilon}),       \tag{F}
$$
where $\Delta$ takes the difference of their functions, we have for $a,c\ge b$
$$
          R |\Im\Delta L^0_{ac}(s_0)|\le C_b(\omega+\omega^2)+o(1).
                                                                    \tag{G}
$$
To verify this, the zeroth order term in the multiplier expansion is real. The linear terms of opposite-endpoint type $\beta$ cost $O_b(\omega/R)$ by (D). The same-endpoint terms $e_+^T X A e_-$ or $e_+^T A X e_-$ are, by reflection and the commutator, $\pm i(\sigma^2-r^2)/2$. Since $r=\sigma-S_0$, (D) and (F) imply $\Delta r=O(R^{-3/4}k^{1/4}+R^{-1+\epsilon})$. Thus the **difference** of those linear terms is $o(1/R)$ by (B), taking $\epsilon<1/4$. The terms with at least two $X$ factors are bounded by $C_b\omega^2/R+o(1/R)$ from (C) and the same commutator, now at real length without any displacement losses. All fixed multipliers with $a,c\ge b$ have similarity bounds depending only on $b$ here. This proves (G). The distinction between the individual terms and their differences matters, since (B) alone does not imply $R a(s_0)^2\to0$.

## 3. Two comparisons on actual zero rows

Fix a reference channel $\mu$ and its row $(b,h)$. The positive support is denoted $\mathcal B$, with $H=\{a\in\mathcal B:a>b\}$ and $J=H\cup\{b\}$. Suppose **no competitor with the same positive support has the same mass at $b$**. We will get a contradiction. Only competitors containing the row $(b,h)$ need be considered. If a competitor has different positive support and at least one of the two channels is infinite, the support calculation following (12) of [the matrix note](matrix.md) shows that there is a differing coefficient with exponent $d_*<b$ in the uncorrected implicit-root series. This part of that proof is algebraic: small $c$ is the unique possible generator of $b-c$ for all sufficiently small $c$ in the infinite support, so (12) identifies the rational upper product and then all remaining lower frequencies by descending induction. No asymptotic estimate on actual zeros is used for this algebraic implication.

We will first match the **positive supports**, and only then compare masses. If every radius is repeated this is automatic. Otherwise let $b$ temporarily be the largest singly occurring radius. Its upper set $H$ consists of all the larger radii in either of the two channels being compared, since they are repeated. There is exactly one channel on each side containing $b$, so the actual row is matched at **all** large samples. Even for finite channels any difference of their supports would produce a first differing exponent $d_*<b$ by (12) applied to their largest difference below $b$, since $H$ is common. We will see in §4 that (I) below cannot hold on all samples. This gives one matched positive support, and subtraction from the multiset gives the other. This preliminary argument uses only the different-support test. After this grouping, there is always a same-support competitor when we return to any fixed reference channel and row. At most one possible competitor has different support, and in that comparison at least one channel is infinite since the two positive supports include an infinite one. A channel with no positive support is fixed by normalization.

Use [the normalized odd determinant, (9)](matrix.md), its small-row scaling, and $t=z e^{ibz}/i$, $u_a=e^{i|a-b|z}$. Put
$$
 \eta=\min\left(1,\ \min_{a\ne b}|a-b|/b\right)>0,\qquad
 \alpha=\eta/4
$$
over the four positive supports, with empty inner minimum ignored. Use $0<\epsilon<\eta/32$ in (E). The actual simple zeros near the even-index centers are
$$
  z_j=X_j+\frac{i}{b}\log(X_j/h)+O(R^{-\alpha}),\qquad
     X_j=\frac{\pi/2+2\pi k_j}{b},
$$
where the $k_j$ are consecutive integers, the first $X_j\ge s_0$ as close as possible, and the sample length is at most $\log R$. Indeed on the fixed bounded disks the normalized determinant is $t-h+O(R^{-\eta}+R^{-1/2+\epsilon})$ by the phase cost in [the matrix note, §3](matrix.md) and (E). Its zero is simple and odd by the row result and (9). This estimate gives $t=h+O(R^{-\alpha})$ at the zero, and the displacement estimate follows using $z/X_j=1+O(\log R/R)$. A competitor occupying the same disk and actually sharing the zero satisfies the same equation there.

### Same positive supports

Let $v_b=1$ and $v_H=-C_{HH}^{-1} C_{Hb}$ for $C_{ac}=1/(a+c)$. As in the matrix note, compare
$$
            B_\mu(z)=h/p_{\mu,b}+\frac{z}{i}\,v^T L^0_{\mu,JJ}(z)v .
$$
If $\mu,\nu$ with equal positive support share an actual zero, then
$$
              (B_\mu-B_\nu)(z_j)=O(R^{-\alpha/2}).              \tag{H}
$$
The unweighted error in (E) requires an additional cancellation. In the difference of the two normalized determinants the pure terms cancel. The terms from the mass differences cost $O(1/R)$ and the leading difference of the $L^0$ terms is
$$
       \frac{\Delta S_0}{i}\left[\left(\sum_{a\in J}v_a/a\right)^2
                                  +O(R^{-\alpha})\right]
                  +O(R^{-1+\epsilon}).
$$
Indeed by (E) each entry difference has the rank-one part $\Delta S_0/(ac)$ and an error $O(R^{-1+\epsilon})$. First remove all terms involving an explicit phase (other than the bare diagonal), **in the complete permutation expansion**. Any such term surviving subtraction has both the $O(1/R)$ phase cost from the small-row argument in §3 of the matrix note and at least one mass or $L$ correction, hence is $O(R^{-3/2+\epsilon})$. For a small diagonal mass correction the phase of that row or column cannot occur elsewhere in the permutation. A phase inside $L$ itself retains the bound on its coefficient from (E). In the remaining phase-free terms, telescope one entry at a time. These cofactors are bounded and differ from their limiting values at $t=h$, $u=0$ by $O(R^{-\alpha})$. A small row insertion of $L^0$ additionally carries $u_a/t=O(R^{-\eta})$, so only boundedness is needed for its cofactor. The limiting normalized large adjugate is $vv^T$. The coefficient of $\Delta S_0$ is nonzero since the rational interpolant gives
$$
      \sum_{a\in J}v_a/a=\frac1b\prod_{a\in H}\frac{a-b}{a+b}.
$$
As both determinants vanish at the sample, $\Delta S_0(z_j)=O(R^{-1+\epsilon})$. Thus **every** $L^0$ difference is now $O(R^{-1+\epsilon})$. Freezing all cofactors at their limiting values costs $O(R^{-1+\epsilon-\alpha})$ in the difference. The mass on the $b$ diagonal contributes $h\Delta(1/p_b)/z_j$ to this accuracy. The other mass terms vanish at the limit, because a higher bare diagonal tends to zero and removing a small identity diagonal still leaves the singular large block. This gives (H).

The difference $B_\mu-B_\nu$ is analytic in the disk $|z-s_0|\le K\log R$ with size $O(R^{1/2+\epsilon})$. If the two masses differ, it **cannot** be $o(1)$ at $s_0$. Indeed such a value would force (F) by (E), (13) and the same nonzero rank-one coefficient. Then (G) would give
$$
        h|\Delta(1/p_b)|\le C_{\mathcal B,b}(\omega+\omega^2)+o(1),
$$
impossible for sufficiently small $\omega$. Whenever we choose parameters, take $\omega$ sufficiently small for all the nonzero same-support differences at this row.

### Different positive supports, at least one infinite

Take the first differing uncorrected exponent $d_*<b$ described above. At a shared zero we have
$$
      \sum_{d\le d_*} e^{idz_j} A_d(z_j)
                       = O(R^{-d_*/b-\delta}),                 \tag{I}
$$
with a finite set of distinct exponents $0\le d\le d_*$ independent of small cuts, some $\delta>0$ independent of those cuts and analytic coefficients bounded on $|z-s_0|\le K\log R$. Uniformly there $A_{d_*}$ tends to a nonzero constant.

To verify (I), form the two implicit equations by omitting the masses and every explicit phase from (9) except its bare diagonal. Retain the full constant-phase tail matrix $L^0(z)/i$ as an analytic coefficient. The normalized determinant now depends on $t,u$ and $L^0(z)$ analytically near $h,0,0$, with derivative one in $t$ at that point. Its implicit root in $t$ is holomorphic in $u$ on a fixed small polydisk and in $z$ on the large logarithmic disk, by (E). At each sampled zero the actual $t$ differs from this root by $O(R^{-1})$, since the omitted phases with their required row scalings cost $1/R$ and the derivative stays close to one. Expand that root in $u$ through total degree greater than $1/\eta$. Substituting the true $u$ at the sample, and grouping equal exponents, gives (I) by subtraction. The first possible exponent above $d_*$ is separated from $d_*$ by a fixed gap up to $b$, since the generators below every fixed number $<b$ form a finite set with a positive minimum. Thus the discarded terms admit the displayed $\delta$, also taking $\delta<1-d_*/b$. The coefficient limits are the uncorrected ones since $L^0=o(1)$ throughout the disk. This argument only bounds the **coefficients** on that disk. The exponential factors are substituted at the actual zeros, where they have small modulus.

## 4. A perturbed sampling argument

Let $\Delta_0=2\pi/b$. Use $n=\lfloor q\log R\rfloor$ consecutive samples starting at index zero, with $0<q<1$ a small fixed constant. Use the coordinate
$$
  w=(z-\zeta)/\Delta_0,\qquad
  \zeta=X_0+i\log(X_0/h)/b ,
$$
so that $w_j=j+O(R^{-\alpha})$ for $0\le j<n$. The variation of the ideal logarithmic heights is $O(\log R/R)$. The following two statements suffice, choosing parameters for the finitely many competitors together.

1. Equation (I) is impossible if it holds except at $n/(8M)$ or fewer samples, where $M$ is the number of its exponents. This includes the case of no omissions required for the preliminary grouping in §3.
2. If (H) holds on at least $n/(8M)$ samples for a given competitor, then $(B_\mu-B_\nu)(s_0)=o(1)$. When no different-support comparison is needed, use $M=1$.

### Proof of statement 1

For the fixed list of exponents put $\lambda_d=\exp(i d\Delta_0)$. They are distinct since $0\le d\le d_*<b$. We first give a finite-dimensional interpolation bound. With $L=\lfloor n/(2M)\rfloor$, for polynomials $Q_d$ of degree at most $L$,
$$
 \max_d\ \sup_{|w|\le2n}|Q_d(w)|
 \le C_1^n \max_{0\le j<n}\left|\sum_d \lambda_d^j Q_d(j)\right| .     \tag{J}
$$
The constant depends only on the fixed list and mesh. Indeed the generating function of the sequence on the right has denominator $\prod_d(1-\lambda_d z)^{L+1}$ of degree $N=M(L+1)\le n$ and numerator of degree $<N$. The latter assertion follows by applying $z\,d/dz$ successively to geometric series. If the first $n$ sequence values are bounded by $A$, each numerator coefficient is bounded by $2^N A$. Expand in partial fractions on disjoint fixed small circles about the reciprocal roots. Every coefficient of $(1-\lambda_d z)^{-l}$ is bounded by $C_2^n A$ by the Laurent integral, since the denominator modulus there is bounded below by $c_2^n$ with $c_2>0$. In the $d$th polynomial these coefficients multiply $\binom{w+l-1}{l-1}$, of modulus at most $2^{3n}$ on $|w|\le2n$. Uniqueness of partial fractions gives the original $Q_d$. This proves (J).

For nodes $w_j$ replace $\lambda_d^j Q_d(j)$ by $\exp(i d\Delta_0 w_j)Q_d(w_j)$. The error in each sum is at most $C_3 R^{-\alpha}$ times the left side of (J), by a unit-radius Cauchy bound for the polynomial derivatives around the nodes and boundedness of the exponentials in that narrow complex strip. Thus (J) holds with $2C_1^n$ on the perturbed grid if $q\log C_1<\alpha/2$.

The functions $A_d(\zeta+\Delta_0 w)$ are uniformly bounded on $|w|\le B n$ for any prescribed fixed $B>2$ by taking $K$ large enough, then the cut small enough. Approximate each by its Taylor polynomial $P_d$ of degree $\lfloor n/(4M)\rfloor$ there about zero. On $|w|\le 2n$ the error is $O((2/B)^{\lfloor n/(4M)\rfloor+1})$. Choose $B$ so large that this is $O(R^{-d_*/b-\delta})$.

For the set of omitted indices $\mathcal H$, put
$$
        W(w)=\prod_{j\in\mathcal H}(w-w_j)/n^{|\mathcal H|}
$$
where the denominator divides the entire product. The modulus is at most $3^n$ on the sample nodes and at least $2^{-n}$ at $w=-n$. Use (J) on the perturbed nodes with
$$
                 Q_d(w)=W(w)e^{id\zeta} P_d(w).
$$
Their degrees are at most $L$ for large $n$. The sums at the nodes are at most $O(3^n R^{-d_*/b-\delta})$ by (I), and exactly zero at the omitted nodes. But at $w=-n$ the polynomial belonging to $d_*$ has modulus at least $c_4 2^{-n} R^{-d_*/b}$ by the nonzero uniform limit. Choosing also $q\log(6C_1)<\delta/2$ gives a contradiction. This proves statement 1.

### Proof of statement 2

Choose $m=\lfloor n/(8M)\rfloor$ of the matching samples. Their real-part separations in increasing order are at least $c_5|j-l|$ between the $j$th and $l$th of the chosen nodes in the original $z$ variable. All are within $C_5\log R$ of $s_0$, where $c_5,C_5$ can be fixed for all $q\le1$. At $s_0$ the sum of absolute Lagrange basis values is at most
$$
       (C_5\log R/c_5)^{m-1}\frac{2^{m-1}}{(m-1)!}
                     \le R^{q'\log(C_6/q')+o(1)},\quad q'=q/(8M).
$$
Choose $q$ small enough that the exponent without $o(1)$ is less than $\alpha/4$. Thus by (H) the polynomial interpolant of the difference is $o(1)$ there. Its remainder on the circle $|z-s_0|=K\log R$ is bounded by
$$
                O(R^{1/2+\epsilon})\left(\frac{C_5}{K-C_5}\right)^m
$$
by the Cauchy interpolation formula, using the product of the node-distance ratios. This is $o(1)$ for sufficiently large fixed $K$. It proves statement 2.

The parameter choices are simultaneous and in the following order. Use the support sets to fix the row, the exponent list in any different-support comparison, the exponent gaps, $\eta,\alpha,\epsilon$ and the constants of (J). Choose $q$ small enough for all the amplification bounds, then $B$ and $K$ large enough for the Taylor and interpolation remainders. Choose $j_0,J_0$ sufficiently large for the required cut and smallness of $\omega$, and only then take the sequence (A), the common center (D) and the sample nodes. The constants allowed to depend on the cut are fixed throughout the last limit.

## 5. Completing the identification

Apply statement 1 at the largest singly occurring radius as described in §3 to match the positive supports if necessary. Then fix any reference channel and one of its positive frequencies. If a same-support competitor matches at least $n/(8M)$ samples, statements 2 and (G) contradict the assumption of different masses. Otherwise a different-support competitor must match all but at most $n/(8M)$ samples, since there are just two channels. More explicitly, if both competitors have the same positive support as the reference, one matches at least half of all samples. If just one does, all samples it misses have to match the other. The latter case is impossible by statement 1 with (I), or already by the row theorem if the second competitor lacks this offset. Thus the signed mass is present in a competitor with the same positive support. The same reasoning with the roles reversed shows mutual inclusion of the mass sets, which for one or two slots with known counts is equality of multisets.

Consequently the sum measure is known at every nonzero frequency, and at zero by normalization. The [known-sum trace argument](reduction.md) gives the unordered pair globally. In particular the theorem applies to any positive masses on $b_j=j^{-2}$, or on $b_j=1/(j\log^2 j)$ starting at $j=3$, by the integral test. The latter list obeys no counting estimate $O(t^{-\gamma})$ with $\gamma<1$. The proof here obtains (A) by a weighted summability argument, without a separate subsequence hypothesis.

For reproduction see [the finite matrix checks](spectral21_check.py) and [the additional sampling checks](spectral21_all_check.py). These are algebraic consistency tests. In particular the selection of a subsequence, limits in the strip and nonvanishing of a recovered coefficient are analytic arguments. The support-sum condition remains essential to this proof, including the isolated rows and the simultaneous scales. Nothing here establishes identification for all continuous spectra.
