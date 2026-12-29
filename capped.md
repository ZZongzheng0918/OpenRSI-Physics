# Sharp support cost of two saturated guesses

This is a further result beyond the minimum of 21 in [the main proof](proof.md). Use the same normalization and merge repeated rays before counting. A saturated ray has design weight $1/18$, or equivalently trace $5/9$ for its effect on the symmetric three-copy space.

**Theorem.** With at least two saturated rays, the minimum support size of a positive weighted projective 3-design in $\mathbb C^3$ is **23**. In particular neither a 21-ray nor a 22-ray optimal measurement can have two saturated guesses.

## Necessity

The weight cap and the two intersection-mass identities in Section 2 of the main proof hold for every support size, since the evaluation map is still isometric. Only the last counting contradiction there used $n\le20$. A pair of saturated rays with squared overlap $2/5$ would force common orthogonal mass $1/16>1/18$ on at most one ray. The pair must therefore be orthogonal. Rotate it to $e_1,e_2$. Its common orthogonal ray $e_3$ occurs with mass $1/48$. The remaining possibilities follow from the kernel zeros. Each row below gives the squared moduli of a unit representative, the total mass, and a lower bound on the number of points.

| Set | Squared moduli | Mass | Count |
|---|---|---:|---:|
| $e_1,e_2$ | two axes | $1/18$ each | 2 |
| $e_3$ | third axis | $1/48$ | 1 |
| $E_1$ | $(2,0,3)/5$ | $25/144$ | 4 |
| $E_2$ | $(0,2,3)/5$ | $25/144$ | 4 |
| $M$ | $(2,2,1)/5$ | $25/48$ | 12 |

Indeed each edge has mass $1/4-1/18-1/48=25/144>3/18$. It remains to justify the last count.

On $M$, make the third coordinate positive and let $z,w$ be the phases of the other two. For the conditional probability on $M$ we have
$$
\mathbb E_M z^a w^b=0
\quad\text{if}\quad 0<\max(|a|,|b|,|a+b|)\le3,
\qquad (a,b)\notin\{(\pm3,0),(0,\pm3)\}.
\tag{4}
$$
In fact use the positive and negative parts of $(a,b,-a-b)$ as the exponents of $x$ and $\bar x$. The common degree is the displayed maximum. Its Haar integral vanishes by phase invariance. For $ab\ne0$, only $M$ contributes. If one exponent is zero and the degree is at most two, multiply the monomial by the squared modulus of the missing first or second coordinate to isolate $M$. In either case the non-phase factor is constant and positive there.

Consider the twelve characters $z^i w^j$ with $0\le i,j\le3$ and $1\le i+j\le4$. Every difference of two index pairs lies in the hexagon in (4). Thus their Gram matrix is the identity except possibly in the two disjoint pairs
$$
(0,1),(3,1)\qquad\text{and}\qquad(1,0),(1,3).
$$
If it is invertible, the support has size at least twelve. Otherwise a unit-diagonal two-by-two block is singular. After interchanging coordinates if needed, $|\mathbb E_M z^3|=1$, so $z^3$ is constant by positivity. The three possible values of $z$ occur with equal mass by (4) and the invertible three-point Fourier transform. For each $k=1,2,3$ all three averages $\mathbb E_M z^{-j} w^k$ for $j=0,1,2$ vanish. For the exceptional $j=0,k=3$, use $(-3,3)$ in (4) and constancy of $z^3$. Inverting the same Fourier transform now shows that within each value of $z$, the first three moments of $w$ vanish. The four functions $1,w,w^2,w^3$ are then orthonormal for the conditional measure, requiring at least four points per class. This also gives twelve. Counting all rows gives $n\ge23$.

## Attainment

Keep the masses in the table. Use the positive square roots of the indicated squared moduli and multiply coordinates one and two by $z,w$ whenever present. Choose conditional laws as follows.

- On $M$, take independent uniform cube and fourth roots of unity for $z$ and $w$ respectively.
- On $E_2$, take $w$ uniform on the fourth roots of unity.
- On $E_1$, take the conjugate pair with real part $1/\sqrt3$ with probability $3/10$ each, and the conjugate pair with real part $-\sqrt3/2$ with probability $1/5$ each.

These give exactly 23 different rays with positive weights and precisely two saturated ones. To verify the design, the ten diagonal moments for $|\alpha|=3$ are the coefficients of the following identity (divide by the multinomial coefficients):
$$
\frac{X^3+Y^3}{18}+\frac{Z^3}{48}
+\frac{25}{144}\left[\left(\frac{2X+3Z}5\right)^3+\left(\frac{2Y+3Z}5\right)^3\right]
+\frac{25}{48}\left(\frac{2X+2Y+Z}5\right)^3
=\frac1{10}\sum_{i+j+k=3}X^iY^jZ^k .
$$

The conditional first and second moments of $z$ on $E_1$ vanish, and the third equals $-1/\sqrt3$ by the double and triple angle formulas. All other phase sums kill the off-diagonals except the comparison of the first and third pure cubes and its conjugate. These cancel since
$$
\frac{25}{48}(2/25)^{3/2}
-\frac{25}{144}(6/25)^{3/2}/\sqrt3=0 .
$$
This proves the sharp threshold. [tensor_check.py](tensor_check.py) tests the complete ordered tensor matrix separately for this construction and for the 21-ray example. The counting argument is analytic and does not rely on a search over designs.
