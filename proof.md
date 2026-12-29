# Twenty outcomes do not suffice for three identical qutrits

**PC-91293.** Zongzheng Zhang · Tsinghua University

## Theorem

Every positive weighted complex projective 3-design in $\mathbb C^3$ has at least 21 distinct rays. This bound is attained. Consequently the minimum number of distinct guesses in the optimal measurement in [PC-91293](https://github.com/OpenRSI-Foundation/physics-commons/issues/11306) is **21**.

The proof uses the evaluation projection in Huai-Ming Yu's proposal and works directly with a complement of dimension **at most two**. The key is to tensor the original vectors with the conjugates of the complementary ones. The resulting vectors have real pairwise inner products even when the complementary vectors themselves cannot be made real.

## 1. The measurement and its moments

Use unit columns $x_i$ to represent the distinct rays. Repeated guesses could first be merged by adding their effects. Write $\mu$ for uniform probability on the unit sphere and $\Pi_m$ for the orthogonal projection onto the symmetric $m$-th tensor power. We use
$$
\int (xx^\dagger)^{\otimes m}\,d\mu(x)=\Pi_m/\binom{m+2}{2}.
$$
For example, divide a standard complex Gaussian by its radius. Independence of phases and the Dirichlet $(1,1,1)$ law of squared moduli give
$\int x^\alpha\bar x^\beta\,d\mu=\delta_{\alpha\beta}\,2\alpha!/(m+2)!$
for $|\alpha|=|\beta|=m$, which gives this identity in the normalized monomial basis.

For a guess $u$ the mean score operator on the ten-dimensional symmetric three-copy space is
$$
\int |u^\dagger x|^2(xx^\dagger)^{\otimes3}\,d\mu(x)
=\frac{I+\sum_{a=1}^3(uu^\dagger)_a}{60}.
$$
Indeed, take the fourth moment, sandwich the last factor against $u$, and group the permutations by the image of the fourth slot, using symmetry on the other three. Its top eigenvalue $1/15$ has the sole eigenline $u^{\otimes3}$. Since the positive effects sum to $I$ their traces sum to ten, giving the bound $2/3$. For equality each nonzero effect must be supported on its top eigenline. Thus optimality is equivalent to the existence of positive weights $w_i$ satisfying
$$
\sum_{i=1}^n w_i(x_i x_i^\dagger)^{\otimes3}=\Pi_3/10 .
\tag{1}
$$
Indeed the effects are $10 w_i(x_ix_i^\dagger)^{\otimes3}$. We have $\sum_i w_i=1$. Equation (1) integrates every polynomial homogeneous of degree $(3,3)$ in $(x,\bar x)$ exactly. Lower matching degrees follow by multiplication by powers of $x^\dagger x$.

## 2. Projection and saturation

Let $V$ consist of the polynomials homogeneous of degree $(2,1)$ restricted to the unit sphere. Its dimension is $6\cdot3=18$. These monomials are independent since a homogeneous identity on the sphere extends by dilation to every complex vector and the change from real coordinates to $(x,\bar x)$ is invertible over $\mathbb C$. Equip $V$ with the $L^2(\mu)$ inner product. Its reproducing kernel is
$$
K_s(x)=30(s^\dagger x)^2(x^\dagger s)-12(s^\dagger x)(x^\dagger x),\qquad \|s\|=1 .
\tag{2}
$$
To see this, rotate $s$ to $e_1$. For $\int\overline{K_{e_1}(x)} x_a x_b\bar x_c\,d\mu$, phases force $\{a,b\}=\{1,c\}$ as multisets. If $c=1$ the integral is $30/10-12/6=1$. Otherwise it is $30/30-12/12=0$. These are exactly the evaluations at $e_1$.

Equation (1) means $f\mapsto(\sqrt{w_i}f(x_i))_i$ is an isometry on $V$. In particular $n\ge18$ and the projection onto its image is
$$
P_{ij}=\sqrt{w_iw_j}\,K_{x_j}(x_i),\qquad P_{ii}=18w_i .
$$
Suppose henceforth that $n\le20$. Put $Q=I-P$, of rank at most two. Call $i$ saturated if $w_i=1/18$. All weights are at most this large, and saturation is equivalent to row $i$ of $Q$ being zero, since $\|Qe_i\|^2=Q_{ii}$. For a saturated index $i$, the quantities $a_k=|x_i^\dagger x_k|^2$ for $k\ne i$ are all $0$ or $2/5$.

**Lemma 1.** At most one index is saturated.

For a saturated $i$, let $D_i=\{k:a_k=0\}$, and use $w(D)$ for total weight. From $\sum_k w_k a_k=1/3$,
$$
w(D_i)=1-1/18-(1/3-1/18)/(2/5)=1/4.
$$
Suppose $i,j$ are two saturated indices. Set $b_k=|x_j^\dagger x_k|^2$, $t=|x_i^\dagger x_j|^2$. The second moment yields
$$
\sum_k w_k a_k b_k=(1+t)/12.
$$
Let $M$ be the total weight outside $D_i\cup D_j$. The intersection $D_i\cap D_j$ has weight $M-1/2$ and has at most one index, since two distinct rays have a one-dimensional common orthogonal complement.

* If $t=2/5$, then $i,j$ both contribute within $M$. Thus
  $(1+t)/12=2t/18+(4/25)(M-2/18)$.
  This gives $M=9/16$, so the intersection has weight $1/16>1/18$, impossible.
* If $t=0$, neither contributes within $M$. Then $(4/25)M=1/12$ and $M=25/48$. The intersection has weight $1/48$, hence exactly one index. Each of $D_i,D_j$ must have at least six indices because $1/48+4/18<1/4$. Their union has at least eleven indices. At most nine remain, giving $M\le9/18<25/48$.

This proves the lemma.

## 3. A real Gram matrix and a determinant

Factor $Q=YY^\dagger$ with $Y$ having two columns, padding with zero columns if necessary. Write $y_i\in\mathbb C^2$ for the transpose of row $i$ of $Y$. Define $v_i=\bar y_i\otimes x_i\in\mathbb C^6$. Their Gram matrix is real. Indeed, for $i\ne j$, writing $z=x_j^\dagger x_i$, we have
$$
v_j^\dagger v_i=\overline{Q_{ij}}\,z
=-\sqrt{w_iw_j}\,(30|z|^2-12)|z|^2 .
$$
An orthonormal basis of their real span can be obtained by Gram–Schmidt with real coefficients, since all pairings are real. The resulting vectors are also complex orthonormal. Extend them to the columns of a unitary $U$ on $\mathbb C^6$. Each $U^\dagger v_i$ is real, so the symmetric unitary $S=\bar U U^\dagger$ satisfies
$$
S(\bar y_i\otimes x_i)=y_i\otimes\bar x_i.
\tag{3}
$$

Consider **any** $2\times2$ unitary $R$. The matrix
$$
S'=(R\otimes I_3)S(R^T\otimes I_3)
$$
is symmetric unitary and obeys (3) with $y'_i=R y_i$. Let $[A\ B]$ denote its first block row, so $A^T=A$ and $AA^\dagger+BB^\dagger=I_3$. For each nonsaturated $i$, $y'_i\ne0$. The first block of (3) gives a nontrivial linear dependence between $Ax_i,Bx_i,\bar x_i$. Therefore the polynomial
$$
f(x)=\det(Ax,Bx,\bar x)\in V
$$
vanishes on all nonsaturated rays.

**Lemma 2.** For each such $R$, $f$ is identically zero.

If there is no saturated ray this follows from the isometry. If there is one, choose the original orthonormal coordinates of $\mathbb C^3$ so that this ray is $s=e_1$ before forming (2)–(3). Reproducing $f$ with the design gives
$f(x)=\sum_i w_i f(x_i)K_{x_i}(x)=c K_{e_1}(x)$
where $c=f(e_1)/18$. The identity holds as a polynomial by homogeneity. Comparing coefficients of $\bar x$ gives, with the ordinary bilinear cross product,
$$
(Ax)\times(Bx)=c\,x_1 D x,\qquad D=\operatorname{diag}(18,-12,-12).
$$
If $c\ne0$, taking the bilinear dot product with $Ax$ forces $x^TA^TDx=0$ identically. Thus $A^TD+DA=0$. Since $A$ is symmetric and no two diagonal entries of $D$ sum to zero (including repetitions), $A=0$. This contradicts $c\ne0$, proving the lemma.

## 4. Rigidity of the blocks

Comparing coefficients of $\bar x$ again shows that $(Ax)\times(Bx)=0$ for every $x$. We record why this implies proportional blocks here. If $\operatorname{rank} A\ge2$, choose inputs giving two independent images. For $h\in\ker A$, apply collinearity to each of these inputs and its translate by $h$. It follows that $Bh$ belongs to both image lines and is zero. Thus $B$ factors through $A$ and the resulting map on $\operatorname{im} A$ sends each vector to a scalar multiple of itself. Applying it to sums of independent vectors makes the scalar constant. The case $\operatorname{rank} B\ge2$ is symmetric. Both ranks cannot be at most one because $[A\ B]$ has rank three. Hence the two blocks span exactly one dimension, with a common invertible factor.

Right multiplication of a block row by $R^T\otimes I_3$ preserves the dimension of the span of its two blocks. Taking $R=I_2$, then the swap matrix, and using the row normalizations of $S$, we can write
$$
S=\begin{pmatrix}
r_1T & r_2T\\
s_1L & s_2L
\end{pmatrix}
$$
with unitary $T,L$ of size three and unit row vectors $r,s$. Indeed if the blocks are $aT_0,bT_0$, then $(|a|^2+|b|^2)T_0T_0^\dagger=I_3$, so the normalization is immediate. The off-diagonal block of $SS^\dagger$ gives $(rs^\dagger)TL^\dagger=0$, hence $r,s$ are orthogonal.

Take $R$ with first row $(1,1)/\sqrt2$. Then $r_1T+s_1L$ and $r_2T+s_2L$ span one dimension by Lemma 2 and the collinearity argument. The coefficient matrix with rows $r,s$ is invertible, so $T,L$ span one dimension too. Absorbing a phase into $s$, we get $S=W\otimes T$ with $W,T$ unitary.

For every nonsaturated $i$, (3) now equates two nonzero simple tensors, forcing $Tx_i$ to be a unit multiple of $\bar x_i$. Hence $|x_i^T T x_i|^2=1$. Lemma 1 implies
$$
\sum_i w_i |x_i^T T x_i|^2 \ \ge\ 17/18 .
$$
But the polynomial has bidegree $(2,2)$. Its Haar integral, by the second moment, is
$$
\frac{\sum_{a,b}|T_{ab}|^2+\sum_{a,b}T_{ab}\overline{T_{ba}}}{12}
\ \le\ \frac{2\|T\|_F^2}{12}=\frac12 .
$$
This contradiction proves the lower bound without any symmetry or equal-weight assumption.

## 5. Attainment

Use the known 21-ray configuration of [Bilyk, Glazyrin, Matzke, Park and Vlasiuk, §5.2.11](https://arxiv.org/pdf/1908.00885#page=28), in the coordinates given in [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/11306). With $\omega^3=1\ne\omega$, take

- the nine cyclic shifts of $(0,1,-\omega^k)/\sqrt2$, $k=0,1,2$, each with weight $2/45$,
- the three coordinate vectors and nine vectors $(1,\omega^a,\omega^b)/\sqrt3$, $a,b=0,1,2$, each with weight $1/20$.

The rays are distinct. For $|\alpha|=|\beta|=3$ the phase sums for $x^\alpha\bar x^\beta$ vanish unless the componentwise differences are multiples of three. The only surviving off-diagonal cases compare two different pure cubes. The three shifts with both of those coordinates nonzero contribute $-3(2/45)/8=-1/60$, cancelled by $9(1/20)/27=1/60$ from the flat rays. The diagonal entries for partitions $(3,0,0),(2,1,0),(1,1,1)$ are respectively
$$
1/20+6(2/45)/8+1/60=1/10,\qquad
3(2/45)/8+1/60=1/30,\qquad
1/60 .
$$
These match $\alpha!/60$ as required. This proves (1) and completes the theorem.

The measurement problem and its earlier dimension bounds appear in [Acín, Latorre and Pascual, §6](https://arxiv.org/abs/quant-ph/9904056). The kernel and the proposal's analysis of the 19-point case are credited to Huai-Ming Yu. The present lower bound does not assume that exclusion. The script [verify.py](verify.py) checks the finite identities and the example in exact arithmetic. The lower bound itself is analytic.

## Parallel work and an extension

During review I read [Qingyun Qian’s #12913](https://github.com/OpenRSI-Foundation/physics-commons/issues/12913) and its [proof](https://github.com/QingyunQian/OpenProblemHunter/blob/f435ab79537403c6ca8add3f472d0f87ceb617d9/problems/quantum-information/PC-091293-qutrit-design/proof.md). The main theorem and the real Gram, determinant and tensor factorization strategy overlap substantially with that submission. The [initial version here](https://github.com/ZZongzheng0918/OpenRSI-Physics/blob/cde8e7ee46ec96cad5dcdeeaca916bb63c40470a/proof.md) uses the intersection counts to leave at most one saturated ray, then symmetry of a diagonal block. I make no priority claim for the shared result.

[An additional sharp bound](capped.md) treats the case of two saturated rays for arbitrary support size. At least 23 rays are then required, and an explicit 23-ray design attains this threshold.
