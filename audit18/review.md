# Independent audit of the finite winding argument for PC-91370

## Scope and conclusion

I checked [the global proof](../proof.md), its [integer checker](../check.py), the [walk enumeration](../walks.py), and the [local calculation](../local.md) with its [interval checker](../local.py). I found no unresolved step in the global proof for the 124 multiples of four from 16 through 508. The local calculation for sides 8 and 12 proves strict local minima and identifies the best uniform twists. It cannot certify either of those global minima by itself. The separate small-torus certificates are outside this audit.

The input from Qiwei Zhang is stronger than a lower bound on the difference of grand energies. I checked [the spectral comparison and long walks, §§1–2](https://github.com/wildfew/square-lattice-flux/blob/49819e9a358c808b685ae2ab2a181737b80f5c7f/research/global-sos.md) and [the revised eight-step multiplier and Gram certificate, §1](https://github.com/wildfew/square-lattice-flux/blob/49819e9a358c808b685ae2ab2a181737b80f5c7f/research/quarter-ratio.md) at the revision cited by the candidate. The deduction below makes explicit why these inputs suffice. Only their plane comparison is needed. Their finite-volume threshold does not enter the argument.

## 1. Spectral and plane comparison

Use the notation of the global proof. For a spectral value $q$ of $K$ and $z$ of $D$, put $t=\sqrt z$, $s=\sqrt{4+t}$, $u=(q-4)/8$, $v=(z-12)/4$. The admissible rectangle is $-4\le q\le12$, $8\le z\le16$. The eight-step polynomial has coefficients
$$
 100 p(u,v)=3267+8692u-12549u^2+7273u^3-1813u^4
 +(-4541-3078u+3134u^2)v+3468v^2.
$$
The older seven-step polynomial would not give the bound used here. With $P_z(q)=(q+t)^2[c+b(q-2t)]$, the checked majorant is
$$
 (\sqrt{4+q}-a)_+/2 \le P_z(q)+10^{-6} p(u,v)(q^2-z)^2.
$$
Expansion gives $P_z(q)=S+c(q^2-z)+bq^3+\ell q$. The coupling of spectral bases of $K,D$ puts weight $|\langle e_q,f_z\rangle|^2/V$ on $(q,z)$. Then $\langle e_q,Rf_z\rangle=(q^2-z)\langle e_q,f_z\rangle$, which forces the order $\tau(U_0^i R V_0^j R)$ for a mixed monomial. No rearrangement of $K$ past $D$ is required. Pairing the spectrum of $H$ with its negative gives the factor $1/2$ in the positive part, including at zero. Summing the lowest $V/4$ eigenvalues gives
$$
 E(H)/V\ \ge\ -a/4+\tau\min(H+aI,0).
$$
Indeed, adding $a$ to each of the chosen eigenvalues and minimizing over all ranks can only decrease the sum. Equality holds at the reference because $K^2=D$ and $K$ has trace zero on each eigenspace of $D$ by residue classes. Exactly $V/4$ states satisfy $H<-a$. The contacts of the scalar majorant at $q=\pm\sqrt z$ are exact.

The lift of a twisted field still has periodic links. The two $R$ factors in the residual have range at most four. A path of length at most 16 which winds on side 16 must take 16 consecutive steps along one directed axis, and the straight term cancels within each $R$. This proves equality of the residual traces on torus and lift for all sides considered here.

For clarity, let $t_I$ and $\delta$ denote Zhang's straight triple and four-face strip averages, respectively. Put $r_n=\binom n{n/2}^2$ for even $n$ and zero for odd $n$. Define $\bar c=\sum r_nc_n$, $\bar b=\sum r_nb_n$ and $b_*=\sum_{n\ge2}r_n b_{n-1}/4$ with zero terms for odd $n$. The stationary value of $a$ solves
$$
 8\bar c+48\bar b-16b_*=0.
$$
With $A_{n,j}$ the sum over closed $n$-step words of the $j$th power of absolute winding area counted with multiplicity, the four bounds to be used in the strip argument are
$$
\begin{aligned}
 B&=-24\big(b_0+4b_2+\sum_{n\ge4}r_n|b_n|\big)-56b_*,\\
 F&=16\sum_{n\ge4} A_{n,2}|S_n|,\\
 M&=\sum_{n\ge4}A_{n,1}(32|c_n|+192|b_n|+104|b_{n-1}|),\\
 10^6 B&\ge18900,\qquad 10^6 b_*\ge120,\qquad
 10^6 F\le57,\qquad 10^6 M\le1266 .
\end{aligned}
$$
Sums involving $A_{n,j}$ range over even $n$. In bounding the replacement of a coarse holonomy by 1, an area $A$ contributes at most $4A\sqrt{2\delta}$ in RMS by splitting each coarse plaquette into four strips. The real-part error of the constant multiplier is at most $16A^2\delta$. The adjacent-pair estimates for the single-face parts give RMS bounds $8\sqrt{h/2}$ and $48\sqrt{h/2}$. The marked edge has RMS at most $13\sqrt{2h}$ from the cited decomposition. Hence the errors give precisely $F\delta+M\sqrt{h\delta}$. For the nonnegative domino terms, the orders zero and two have holonomy one and the later terms are bounded in absolute value. The marked-edge real mean is $-4C+6h+4t_I-2\delta$ by counting the intervals of lengths one through four. Its coefficient is $4b_*$. After the stationary cancellation the bound is
$$
 \bar S-\mathcal C_\infty
 \ \ge\ B h+16b_*(2h-t_I)+(8b_*-F)\delta-M\sqrt{h\delta}.
$$
The identity for the sum of four cosines of a triple and its total, followed by Cauchy–Schwarz on the two neighboring half-sums, gives $|t_I|\le2h$. Both axes must be averaged. Since $4\cdot450\cdot903>1266^2$, the preceding inequality implies
$$
 10^6(\bar S-\mathcal C_\infty)\ \ge\ 18450h+1920(2h-t_I).
$$
The nonnegative Gram form in equation (4) of the eight-step source equals
$$
 18450h+1920(2h-t_I)-\mathcal R_p-1100(G+h).
$$
Combining these two inequalities proves equation (1) of the finite winding argument **before** substituting the scalar majorant. This order is essential. Merely citing a lower bound on the grand-energy gap after substitution would not justify (1).

I reran the provided local replay of [the Bernstein test](https://github.com/wildfew/square-lattice-flux/blob/49819e9a358c808b685ae2ab2a181737b80f5c7f/tools/verify_short_polynomial.py) with the revised coefficients and both slope endpoints, and [the horizontal-gauge Gram check](https://github.com/wildfew/square-lattice-flux/blob/49819e9a358c808b685ae2ab2a181737b80f5c7f/tools/audit_quarter_eight.py). The two branches succeeded at both endpoints. All 2,629 Laurent classes agreed and all 14 integer triangular residuals passed strict positive diagonal dominance. The mixed inner products of the columns $R,(H^2-8I)R,(H^2-8I)^2 R, RT$ recover the required order by cyclicity. The polynomial used for the Bernstein test must be passed explicitly because the default in the generic file is different.

## 2. Finite winding argument

* The quantized mean uses the product-one condition on all plaquette phases. Subtracting a common signed quarter orientation preserves that condition since $4\mid V$. If $d<1/(4V)$, a single squared cosine is below $1/4$ and a single pair penalty is below $1/2$, using $V$ faces and $2V$ pairs. This gives the common orientation needed for the small-deviation estimate. At side 16 the separate cutoff $1/(3\cdot14.1^2)$ and angle $.73$ suffice. The last constant $128(.578+.15\cdot.041)^2/3.14+.15$ is less than $14.1$.
* At displacements divisible by four, $K$ vanishes, $R$ has only the diagonal, and $K^3$ has the diagonal and four axial terms. For the last terms the marked extension of the word is unique. A translation and a quarter-turn average preserve the complete word sum. The $K^3$ diagonal has the incident and exterior coefficients in the manuscript by direct enumeration, including the nonnegative part of mean $24h$.
* In the marked multiplier, expansion of one side gives exactly two plus each nonempty consecutive product with coefficient one. The two product errors cost $2h+4h$ per side, and $1+\Re w_2$ costs $h$. The sine differences contribute at most $2h+2\sqrt{2hG}$. Thus the discarded cost is bounded by $16h+2\sqrt{2hG}\le18d$. For the retained part, the real and imaginary squared norms add. The factors $H_n^2/3$ and $8|b_{n-1}|^2$ are valid without assuming independence of faces or of the holonomy.
* With $\zeta=\xi^{u+v}$, $\Re\langle Z-\zeta\rangle=-\zeta P$. The coefficient $S_n=(-1)^{n-1}Q_n$ therefore gives sign $(-1)^{u+v}$. The charge $15Q_nP/16+4Y_n^2d/(15Q_n)$ leaves $-Q_m J/4$ after summing the four straight words of length $m$. A swap of perpendicular steps changes the transport by a coarse plaquette, costing at most $8\sqrt d$ in normalized RMS. At most $n^2/8$ swaps are needed by choosing the cheaper block order. For the rotation average, rotate the chosen sorting order along with each word. The sorted net axes consist of at most $n/m$ straight cycles, and translation and rotation give normalized RMS $\sqrt J$ for each. Squaring the resulting triangle bound yields the two terms in the stated estimate on $P$.
* In diagonal lattice coordinates a step is a pair of independent signs. Winding with odd $u+v$ corresponds to both diagonal coordinates congruent to $m$ modulo $2m$. Even winding gives both congruent to zero, with exactly $r_n$ zero-winding words to subtract. This gives the counts in the manuscript for odd and even $m$ alike.

## 3. Independent numerical certificate

Run the following command in this directory with Python 3.12 and python-flint 0.9.0.

~~~sh
python -I -B independent.py
~~~

[The program](independent.py) uses 640-bit balls and the formal Taylor series of the nested square roots directly. It imports no candidate or external checker code. It enumerates absolute winding areas by a plaquette counter through order ten. For larger orders $A\le n^2/16$ follows by decomposing a closed walk into simple circuits of total perimeter $n$, bounding each area by its rectangular box and summing. The [output](independent.txt) gives opposite signs for the stationary equation at the two endpoints and confirms the four plane budgets. The equation is affine, $B$ is concave, $M$ is convex, $F$ is independent of the slope and $b_*$ is affine. These checks therefore cover the required stationary slope.

For the finite sizes, the program propagates a one-dimensional nearest-neighbor walk on a cycle of length $2m$. Squaring its masses at $m$ and zero and removing the zero winding term gives the preceding parity counts. It evaluates $H_n$ with all absolute values in place. The defect bound is convex in the slope because $H_n$ is nonnegative and convex, its square is convex, and $Q_n$ at $n\ge1$ is independent of the slope. This permits endpoint evaluation of the entire bound. On all 124 sizes the program verifies
$$
 A_m<.001061364,\qquad B_m/Q_m<.101368 .
$$
For side 16 the two upper sums at the lower slope endpoint are approximately $.00106136353280$ and $.101367667764$. The positive gap after comparison is narrow, but the enclosures separate it strictly.

The independent program uses a common tail for all the plane constants, the slope and the finite sums. By Cauchy's estimate on radius 11 each of $S_n,c_n,b_n$ is bounded by $2/11^n$ in modulus. The area bound above and $r_n\le4^n$ imply that every plane summand is absolutely bounded by $10^8 n^4(2/5)^n$ beyond 480, including the shifted $b_{n-1}$ terms. For the finite sums the manuscript's $Q_n\ge12^{-n}/(32n^2)$, $Y_n\le684/11^n$, and $X_n\le3000n^2/11^n$ suffice since $48/121<2/5$. The successive ratio from 481 onward is below $1/2$. Twice the first bound covers each tail. In the twist estimate the tail is added before division by $Q_m$.

I also reran the original integer checker. Its positive recurrence $8s q=t f+16q^2$ and the sign-aware convolution for $b$ correctly enclose the Taylor coefficients. The identity reducing the incident absolute values applies because the checker tests the required sign and magnitude at both slope endpoints. The term $12 b[n-1]$ compensates the scaling by $12^n$ and the $45$ in the quadratic charge absorbs the encoded factor three in $Y_n^2$. The original result agrees with the independent bounds.

## 4. Local calculation at sides 8 and 12

The uniform four-step identity is verified before taking the torus quotient, avoiding alias assumptions at side eight. The coarse dispersion gives occupied multiplicities $16$ and $(16,16,4)$ respectively. For $m=2,3$ the divided differences of $s'$ of orders one and two have opposite strict signs. Continuity at the endpoints therefore picks twists $(-1,-1)$ and $(1,1)$ respectively.

The Hessian formula differentiates the separated occupied projection. The trace contribution of each direct edge derivative is $-E/(2V)$ by translation and quarter turns. At nonzero momentum, gauge invariance supplies a null vector and the other eigenvalue equals the trace of the Hermitian block. At zero momentum the real symmetric block is scalar by quarter turns. The checker reconstructs the needed columns of each projection by Lagrange interpolation and uses the conjugate entry of the reduced resolvent with the correct indices. All momentum comparisons run in ball arithmetic. The floating conversion selects only the displayed minimum.

My replay gave constant-sector values greater than $.021$ and $.002$ and nonconstant values greater than $.043$ and $.037$ at sides 8 and 12 respectively. Along a unit physical bond direction the projection derivative estimates and the third-derivative bound 20 in the manuscript imply the claimed quadratic excess by Taylor's theorem. The smaller coefficient at side 12 is $.002/2-20/(6\cdot4000)=1/6000$. This calculation gives no statement beyond its prescribed neighborhoods. The global proof for sides at least 16 does not depend on the Hessian.
