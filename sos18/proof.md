# Two finite Laurent certificates for quarter filling

This completes [PC-91370](../problem.json) at $L=8,12$. The [signed winding argument](../proof.md) handles the other 124 sides. We use the notation of that argument, with $H$ the hopping matrix in the question, $K=H^2-4I$, $T$ the sum of the four straight length-four hops and $\tau=L^{-2}\operatorname{Tr}$. The small sides use the spectral comparison idea of [Qiwei Zhang](https://github.com/wildfew/square-lattice-flux/blob/49819e9a358c808b685ae2ab2a181737b80f5c7f/research/global-sos.md). The scalar inequalities, the finite-torus Gram blocks and the exact correction for irrational coefficients below are specific to these sizes.

## 1. Reference and targets

Write $m=L/4$, $\xi=(-1)^{m-1}$. Take $U$ with rightward hopping 1 and upward hopping $i^x$, multiplying each wraparound edge in the positive direction by $\xi$. Each plaquette product is $i$ and each straight cycle product is $\xi$. The two coordinate shifts $A,B$ satisfy $AB=iBA$ and $A^L=B^L=\xi I$. The identity $K^2=12I+T$ at $U$ is proved in [the side-12 reduction, §3](../twelve18/lemma.md) by the shift algebra, so it holds also for side eight. At side eight $A^4=-A^{-4}$ and likewise for $B$, hence $T=0$. At side twelve $12I+T$ has eigenvalues $10,13,16$ with proportions $4/9,4/9,1/9$.

The operators $K$ and $12I+T$ at $U$ commute. In each eigenspace for an eigenvalue $z$ of the latter, $K$ has eigenvalues $\pm\sqrt z$ in equal proportions since $\tau(Kf(12I+T))=0$ for every $f$. Two-step displacements and displacements divisible by four cannot match except for backtracks, which have been removed from $K$. Bipartiteness then splits each branch into opposite eigenvalues of $H$ with equal multiplicity. In particular, precisely a quarter of the spectrum consists of $-\sqrt{4+\sqrt z}$, the lowest band.

Let $\mathcal F_L$ be the following real trace expressions.

* At side eight take the **cubic** $p(u)=44.30+94.04u-183.45u^2+101.22u^3$ and set
$$
 \mathcal F_8=\frac{26415}{24}\tau(K^3-6K^2+72I)
 -\tau\!\left[(K^2-12I)^2p((K-4I)/8)\right].
$$
The [side-eight scalar proof](../eight18/scalar.md) gives
$E(H)/64\ge -(1+\sqrt3)/4+10^{-6}\mathcal F_8$.
Indeed $4\cdot10^6 c>26415$ in that proof, and $h\ge0$.
* At side twelve take exactly $a=43897/25000$ and set $\mathcal F_{12}=\mathcal P$ from [the side-twelve reduction, (3)](../twelve18/lemma.md), in its stated units. Thus $E(H)/144\ge -a/4-\overline S+10^{-6}\mathcal F_{12}$. Every monomial $q^i w^j$ in that scalar polynomial means $\tau(K^i T^j)$. This convention follows by pairing the two spectral decompositions. In particular one must expand $(q^2-12-w)^2$ in **commuting scalar variables first**.

At $U$ both targets vanish and the displayed energy bounds are tight by the band description. It remains to show $\mathcal F_L\ge0$ on the entire bond torus.

## 2. Laurent identities on the actual torus

Orient the $2L^2$ bonds right and up and denote their unit phases by $z_e$. Write $\chi_x=\prod_e z_e^{x_e}$ for a signed integer current. A path contributes the character of its net bond traversal counts, with repeated and reversed bonds counted. We work with real parts and average over translations and the eight square symmetries, calling this operation $\mathcal A$. Thus the label of $x$ identifies all translates, rotations and reflections and also $-x$. Two sums with equal total coefficients at every label have equal averaged real parts. Both trace targets are already invariant. All displacements, including those used to test closure, are taken modulo $L$.

Here are the details of [torus.py](torus.py).

1. Bond number $2(Ly+x)+a$ is based at $(x,y)$, with $a=0,1$ for right and up. A current is packed as $\sum_e x_e 64^e$. Adding the digit bias 32 in every position permits exact decoding. Throughout, the sum of absolute counts for any current is at most 18, so neither collisions nor digit carries can affect this representation. The checker validates the additional paths in the data file separately.
2. For a nonzero current, translate the base of some occupied positive-coordinate bond to zero, retaining the sign of its count. Changing the overall sign corresponds to conjugation. On the first visit, the orbit routine records all eight images, reversing the sign and shifting the base for a reversed bond, and all ways to move one occupied base to zero. Thus every later representative of that orbit is found. Distinct labels cannot be merged because every recorded operation is an allowed symmetry or sign change.
3. The path table counts paths from zero, first a prescribed number of long hops, then unit hops. Multiplicities are integers. To expand $\tau(H^hT^j)$, split into two such paths ending at the same site, traversing the second path backwards. This gives a word $T^k H^h T^{j-k}$ under the trace, hence the required moment by cyclicity. For $h=0$ direct closed paths suffice. Translation averaging accounts for the normalized trace. One endpoint per square-symmetry orbit suffices, with its orbit size as multiplicity. Folding each coordinate to $[0,L/2]$ and sorting leaves two choices of sign per interior coordinate and two permutations for unequal coordinates. A binomial expansion supplies $\tau(K^iT^j)$.
4. For Gram blocks, take all distinct currents of paths from zero of length $7$ or $8$ for $L=8$ or $12$, respectively, grouped by endpoint. Only a single endpoint in each square-symmetry orbit is needed. Also use the 13 explicit auxiliary lists at side twelve, needed for degree 18 from $K^3T^3$. They use currents of length at most nine with a common endpoint in each list. Even without a particular path realization each listed character gives a valid square.

## 3. Reduced Gram matrices

In each block let the reference value of $\chi_x$ at $U$ be $i^{r_x}$. Split the list according to the parity of $r_x$ and keep the first member $y$ in each part as its reference. Use the column $b$ of differences
$$
 b_x=\chi_x-i^{r_x-r_y}\chi_y,\qquad x\ne y
$$
within the corresponding parts. The coefficients are real signs. Under any translation or square symmetry of $U$ every difference is still zero. Indeed, the resulting field has the same straight cycle products and either the original or conjugate plaquette products. It is gauge equivalent to $U$ or $\bar U$, since the ratio is flat with trivial holonomies. Gauge factors cancel for paths with equal endpoints. This also explains why the two real signs are sufficient.

A real symmetric positive matrix $M_b$ gives a nonnegative averaged polynomial $\mathcal A(b^*M_b b)$. For each lower triangular entry $(i,j)$, expand the two differences and take their real product with conjugation on one side, using multiplier 1 on the diagonal and 2 off it. This gives at most four labels per entry. The certificate matches **all nonconstant labels** of the target by this rule. The remaining difference is constant and is zero by evaluation at $U$. In particular dropping the constant does not allow any unknown energy offset.

## 4. Exactness of the stored certificates

Run [verify.py](verify.py) with assertions enabled. The data are [side8.json](side8.json) and [side12.json](side12.json). They contain lower triangular integer matrices $B_b$ with a common denominator $D$, so the central matrices are $M_b=B_b/D$. There are 6 blocks at side eight and 26 at side twelve. The Gram factor test follows the integer residual method in [Zhang's audit](https://github.com/wildfew/square-lattice-flux/blob/49819e9a358c808b685ae2ab2a181737b80f5c7f/tools/audit_global_sos.py). For each block it successively subtracts integer rank-one squares from
$$
 10^{18}(10^5 B_b-DI).
$$
Every remaining diagonal exceeds the sum of absolute off-diagonal entries in that row. Strict diagonal dominance and symmetry prove positive definiteness. Only the exact residual matters, irrespective of the integer square-root heuristic. Thus $M_b>10^{-5}I$.

The coefficient check uses [target.py](target.py). For side eight all coefficients are rational. For side twelve the only quantities needing enclosures are the coefficients of
$$
 -10^6[P(12+w)+C(12+w)(q^2-12-w)+B(12+w)q^3].
$$
The verifier recomputes these by the five Hermite conditions for $P$ and the three values and leading coefficients for $C,B$ in powers of $w$. The nodes are $-2,1,4$. The scaling $10^6$ is applied before the linear solves. The interpolation matrices are nonsingular by root counting. Arb balls at 300 bits establish, for each of the twelve nonconstant coefficients $u_{ij}$, a rational center $v_{ij}$ with
$|u_{ij}-v_{ij}|<10^{-22}$. The remaining $\lambda$ terms are all exact rationals. The central identity at every nonconstant label is checked with integers after multiplication by $D$.

For each of these twelve indices the file stores a sparse rational family $Y_{ij,b}$ of symmetric blocks. Direct expansion checks that its label coefficients agree with $\tau(K^iT^j)$ away from the constant label. Thus the matrices for the exact target are
$$
 M_b+\sum_{ij}(u_{ij}-v_{ij})Y_{ij,b}.
$$
The norm of an elementary symmetric entry pair, or a single diagonal entry, is 1. The verifier bounds the total perturbation to **any** block by summing the absolute lower triangular entries over **all** directions and blocks and multiplying by $10^{-22}$. The result is $3199/(3\cdot10^{22})<10^{-5}$. Hence every corrected block remains positive definite. Each correction acts on the same differences that vanish at $U$, so the constant-term argument applies to the corrected sum.

The exact expansions have 775 and 2,769 nonconstant labels respectively. This proves $\mathcal F_L\ge0$ and global optimality at both remaining sizes.

## 5. Equality

The question asks only for attainment, but the positive definiteness gives a classification as well. At equality every averaged sum is zero. Each individual square at every translated and rotated block must then vanish. In particular **any** two base paths of the prescribed common length, from the same vertex to the same endpoint, whose ratio at $U$ is real must have that same ratio in the minimizing field. The reference difference basis gives this by division, including two nonreference paths. A block omitted because both parity groups have size at most one imposes no condition. Reflection or rotation changes a reference ratio at most by conjugation, which fixes a real sign.

Take a closed walk of even length at most twice the base length and real reference holonomy. Split it in half and reverse the second half, obtaining two paths with the same endpoints. Append the same arbitrary walk to both to reach the common base length. The preceding condition forces the exact reference holonomy on the closed walk. Apply this to a plaquette traversed twice, to the boundary of two neighboring plaquettes and to each straight cycle. The first gives $z_f^2=-1$, the second $z_f z_g=-1$ and the third fixes the twists to $\xi$. Thus all plaquette products are the same $i$ or all are $-i$, with the prescribed cycle products. Conversely these fields are gauge equivalent to $U$ or its complex conjugate and attain the minimum.

## 6. How the proof data were found

We searched for a spectral majorant with small correction cost at the finite band energies, using scalar polynomial fitting followed by exact checks. An early quadratic at side eight did not yield a suitable trace certificate. The cubic and the three-level interpolation at side twelve gave feasible targets. We grouped open paths by endpoint, removed the two reference phases, and alternated a positive-semidefinite projection with a linear projection matching Laurent coefficients. At side twelve an additional projection enforced the two reference null vectors together with the linear equations. Thirteen classes outside the eight-step blocks required the extra nine-step lists. Sparse rational elimination on the reduced entry columns corrected rounding and produced the twelve directional identities. Only the supplied integers and the verification code are used in the proof. The recorded [output](results.txt) can be regenerated without the optimizer.
