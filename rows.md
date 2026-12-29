# Right-half-plane zero rows of a summable line spectrum

Use [the one-channel determinant](reduction.md) for an even probability $\mu$ on $[-1,1]$. Assume the sum $S$ of its distinct positive support points is finite. The support outside zero is then discrete, possibly with accumulation at zero. Let $\mathcal B$ denote the set of positive support points. For each $b\in\mathcal B$ define
$$
 h_b=\frac1{2b}\prod_{a\in\mathcal B,\ a>b}
       \left(\frac{a-b}{a+b}\right)^2,\qquad
 X_{b,k}=\frac{\pi(k+1/2)}{b}.
$$

**Row theorem.** For every fixed $b$ there is a row of simple zeros
$$
 z_{b,k}= X_{b,k}+\frac{i}{b}\log(X_{b,k}/h_b)+o(1),
                  \qquad k\to+\infty,                              \tag{1}
$$
and the conjugate row. For a given $b$ a sufficiently small fixed disk about each displayed center contains exactly one zero for all large $k$. In particular (1) does not claim that all exceptional zeros belong to a finite set. The masses are arbitrary positive numbers, with an optional atom at zero.

## 1. A real-axis bound for any small-frequency remainder

Use the centered frequency Gram operator $G_z$ with kernel
$$
 S_z(\xi,\eta)=\int_{-z/2}^{z/2}e^{it(\xi-\eta)}\,dt
       =\frac{2\sin((\xi-\eta)z/2)}{\xi-\eta}
$$
with the diagonal value $z$. Its determinant $\det(I+G_z)$ equals the time determinant by interchanging the Gram factors for real lengths, then by analytic continuation. Use the same notation with subscript $0$ for a remainder measure $\nu$ equal to the restriction of $\mu$ to $[-\tau,\tau]$. In particular $G_{0,R}$ is positive for real $R>0$. All operators are trace class by the displayed rank-one integral. Write $A_R=(I+G_{0,R})^{-1}$ on $L^2(\nu)$ and $e_t(\xi)=e^{it\xi}$.

We claim
$$
 \log D_0(R)=O(\sqrt R\log R),\qquad
 a(R)=(\log D_0)'(R)=O(R^{-1/2}\log R).                              \tag{2}
$$
For the first estimate project onto the coordinate span of the atoms $|\xi|>R^{-1/2}$, together with polynomials of degree at most $\lceil10\sqrt R\rceil$ on the remaining support. The dimension is $O(\sqrt R)$ by summability. For $|t|\le R/2$, the Taylor polynomial of $e^{it\xi}$ gives exponentially small error $O(e^{-c\sqrt R})$ there by the factorial remainder for a real argument with $|t\xi|\le\sqrt R/2$. Thus the sum of eigenvalues past this dimension is at most $O(R e^{-2c\sqrt R})$ by the variational trace bound applied to the orthogonal complement. All eigenvalues are at most the trace $R\nu(\mathbb R)\le R$, proving the logarithmic bound.

The endpoint formula is $a(R)=\|A_R^{1/2}e_{R/2}\|^2$, since the two endpoint contributions to $G'_{0,R}$ agree by symmetry. It decreases with $R$ by translating the endpoint to zero and enlarging the integration interval in positive operator order. This proves the second bound in (2). More generally,
$$
 \sup_{|s|\le R/2}\|A_R^{1/2}e_s\|
 \le \sqrt{a(R/2)}=O(R^{-1/4}\sqrt{\log R}).
$$
Indeed one can use a subinterval of length $R/2$ having $s$ as an endpoint and translate or reflect the subinterval.

## 2. Vertical continuation and the Schur correction

For each fixed $C_1$ the following holds at both endpoints:
$$
 \|A_R^{1/2} e_{\pm R/2+i v}\|
       =O(R^{-1/10} e^{\tau|v|})\qquad (|v|\le C_1\log R).             \tag{3}
$$
For $v>0$ pair $A_R^{1/2}e_t$ with a unit vector and multiply the resulting analytic scalar function by $e^{i\tau t}$. Its modulus is bounded by one in the upper half-plane, and by the last estimate of §1 on $[-R/2,R/2]$. At the indicated points the harmonic measure of this interval is $\pi^{-1}\arctan(R/v)$, tending uniformly to $1/2$. Applying the Poisson upper bound to the logarithm gives (3), since $1/10<1/8$. Equivalently the upper bound follows by subtracting the harmonic measure times the logarithm of the boundary bound and using the maximum principle on expanding half-disks. The lower half-plane uses $e^{-i\tau t}$.

Fix $C>0$ and choose $\tau>0$ so small that $\tau C<1/10$. Uniformly for $z=R+iY$, $0\le Y\le C\log R$,
$$
 \|A_R^{1/2}(G_{0,z}-G_{0,R})A_R^{1/2}\|_1=o(1) .                  \tag{4}
$$
Indeed integrate the two vertical endpoint segments, whose rank-one integrands have trace norm after sandwiching at most $O(R^{-1/5}e^{\tau Y})$ by (3). Thus the remainder determinant does not vanish, and its inverse operator is $A_R^{1/2}(I+o(1))A_R^{1/2}$ in the sense that the middle factor tends to identity in operator norm.

For each fixed signed outer frequency $a$ with $|a|>\tau$ the bound (3) continues to hold with $e_t$ replaced by $e_t/(a-\xi)$. For $a>\tau$ use
$$
 \frac{e_t(\xi)}{a-\xi}=\int_0^\infty e^{-a u}e_{t-iu}(\xi)\,du.
$$
Up to $C_2\log R$ apply (3) with a larger fixed constant and integrate $e^{-(a-\tau)u}$. Beyond that cut use the trivial bound $e^{\tau|\Im t|} e^{\tau u}$ and take $C_2(a-\tau)>1$. The negative case follows by reflection and the same argument.

Split off all signed frequencies with $|a|>\tau$, a finite list with masses $p_a$. By the Schur complement, after factoring out $D_0(z)\prod_a p_a$ the determinant is the determinant of the finite matrix
$$
 M_{ac}(z)=\mathbf 1_{a=c}/p_a+S_z(a,c)-E_{ac}(z).
$$
Here $E_{ac}$ is the product of the two cross kernels with $(I+G_{0,z})^{-1}$ between them, integrated against the remainder measure. Equations (3)–(4) and the multiplier bound give
$$
 |E_{ac}(z)|\le O(R^{-1/5}e^{\tau Y})\,
                e^{(|a|+|c|)Y/2}
           =o(1)e^{(|a|+|c|)Y/2}.                               \tag{5}
$$
Indeed each cross kernel is a sum of two exponentials in its outer frequency multiplied by $e_{\pm z/2}(\xi)/(a-\xi)$ up to constant phase factors. The bilinear pairing rather than the Hermitian one causes no change to the norm estimate because $A_R$ has real kernel in the sense of commuting with complex conjugation. Empty remainder spaces are allowed.

## 3. The finite limiting matrix at a prescribed row

Fix $b\in\mathcal B$ and use $C>1/b$ and $\tau<b$ as above. Put $z_0=X_{b,k}+i\log(X_{b,k}/h_b)/b$, $z=z_0+\zeta$ with $\zeta$ in a fixed bounded disk. Multiply row and column $a$ of $M$ each by $e^{i|a|z/2}$ if $|a|\ge b$, and each by $X_{b,k}^{-1/2}$ otherwise. The factors never vanish, and (5) is now $o(1)$ entrywise. Frequencies $|a|<b$ give the identity block with vanishing off-block entries, since $e^{|a|Y}=o(X_{b,k})$. In the large block the off-diagonal same-sign entries tend to zero. Opposite signs at magnitudes $a,c\ge b$ give $i/(a+c)+o(1)$. The diagonal vanishes except at $\pm b$ where it is $w+o(1)$ with $w=z e^{ibz}$.

Let $C_b$ be the positive Cauchy matrix $(1/(a+c))_{a,c\in\mathcal B,\ a,c\ge b}$, let $C_>$ omit $b$, and let $E$ denote the diagonal projection at $b$. The large block is
$$
 \begin{pmatrix} wE&iC_b\\ iC_b&wE\end{pmatrix}+o(1).
$$
Its determinant is $\det(C_b)^2+w^2\det(C_>)^2+o(1)$ by adding and subtracting the two blocks, with empty determinant one. The Cauchy formula gives $\det C_b/\det C_>=h_b$. This ratio also follows by taking the Schur complement of $C_>$ and evaluating the rational interpolant with poles $-a$ at the extra point $b$. Explicitly $1/(t+b)$ minus its interpolant in the span of $1/(t+a)$, $a>b$, vanishes at all $a>b$ and has residue one at $-b$. These data give
$$
 \frac{1}{t+b}\prod_{a>b}\frac{t-a}{t+a}\frac{b-a}{b+a},
$$
whose value at $t=b$ is the required ratio.

Since $w^2\to-h_b^2 e^{2ib\zeta}$ uniformly on compact sets, the scaled determinant tends to $\det(C_b)^2(1-e^{2ib\zeta})$. The limit has a simple zero at the center. The argument principle on each fixed circle of radius less than $\pi/(2b)$ proves (1), with the same conclusion for conjugates by reality.

For a frequency $b$ absent from a candidate spectrum, the same scaling at height $\log R/b+O(1)$ gives instead a nonzero limiting determinant, since the $wE$ block is absent. More generally for any fixed height offset, the same calculation identifies precisely which rows can approach the indicated centers. Thus existence of a row and its offset can be tested on a competing product, without excluding unclassified zeros elsewhere.

## 4. Comparing the two decompositions

Write $H_j(b)$ for the positive product of $(a-b)/(a+b)$ over higher positive frequencies $a>b$ of channel $j$. The union of pairs $(b,h_b)$ is determined with multiplicity.

For the determinant $D_j$ there is a row with real coordinates asymptotic to $\pi(k+1/2)/b$ and imaginary coordinates asymptotic to $\log(X/h_b)/b$ with $h_b=H_j(b)^2/(2b)$, at each $b\in\mathcal B_j$. Here and below the errors are additive $o(1)$. See the row theorem above. For a fixed such center, §3 there gives local uniform convergence after nonvanishing normalization. An absent frequency contributes a nonzero constant. A present frequency with different $h_b$ contributes a nonzero value at the center, since the limiting center determinant is proportional to the difference of the two squared positive $h_b$ values. The number in a sufficiently small disk about each center is therefore exactly the multiplicity of $(b,h_b)$ in the two-channel list, for all sufficiently large $k$. Comparing any two factorizations of the entire product in both directions proves the assertion about (1).
