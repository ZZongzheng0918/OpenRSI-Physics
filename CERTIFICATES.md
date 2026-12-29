# Proof and certificate map

The theorem concerns every finite Hermitian bath, every positive duration and arbitrary qubit frames. The algebraic checks below are for the indicated finite identities. Their use for all schedules follows from [the main argument](quaternion.md). There is no official checker for this problem.

| Proof step | Finite verification | What connects it to the theorem |
|---|---|---|
| §§1–2, quaternion covariance | [verify.py](verify.py), functions `qmul`, `orthogonal_maps` | Signed units $\pm1,\ldots,\pm4$ encode $\pm(1,e_1,e_2,e_3)$. All 256 entries in the Gram matrix of $a\mapsto e_b a\bar e_c$ equal those of $4I$. Thus equality of maps implies equality of real covariance blocks. |
| §3, six edges | [verify.py](verify.py), geometry | Heights $w$, first moments $v$, doubled times $d$ and the minors use the order of §3. The sign in the fourth-order determinant expansion is the Laplace sign for zero-based row indices $i,j$ and columns 2,3. All intermediate monomial powers are at most 11, so base 32 cannot carry. |
| [Second derivation](alternate.md) | [alternate.py](alternate.py), certify | The cofactor deletion constructs the two Hodge duals. The four moment conditions and two area conditions are zero polynomials. Every nonzero coefficient of the cubic obstruction is negative. This proof uses the same input hypotheses and some shared minors. |
| §§4–5, five blocks | [verify.py](verify.py), block_energy | The exact excess is $L^3/8$ by substitution. A second estimate uses $2.236<\sqrt5<2.237$ and positive interval endpoints. |
| Attainment | [verify.py](verify.py), upper | The sequence is the one supplied by [Huai-Ming Yu](https://github.com/OpenRSI-Foundation/physics-commons/issues/11416). Details below. |

## Independent computation of the polynomial coefficients

[interpolate.js](interpolate.js) evaluates the forms at integer points without a polynomial library. Set $m_{ij}=w_i v_j-w_j v_i$, $\delta=m_{13}>0$. Cramer's rule gives a matrix $Z$ with three columns indexed by $k=0,2,4$, even rows $\delta I$ and odd entries $-m_{k3},-m_{1k}$ in column $k$. Its columns form a basis of the hat-moment kernel. For cyclic $(k,i,j)$ in $(0,2,4)$ the test bivector in §3 is $-Z_i\wedge Z_j/\delta$. Both lie in the exterior square of that kernel and agree on all even coordinate pairs, which determine them. This gives the reversed cross product of rows in the script.

Subtracting row zero gives the volume test without the six-term Laplace expansion. For the second proof, the even entries of $X,Y$ are the evaluation rows $B,C$ respectively, by the cofactor formula. The missing entries follow by the same elimination. Direct integration along all six edges gives $3\oint X^2\,dY$.

For a homogeneous polynomial of degree $d$ set $l_5=1$. Sample $l_i=1+n_i$ with nonnegative integers $n_i$ and $\sum_{i=0}^4 n_i\le d$. The resulting grid is downward closed. Taking forward differences along each coordinate gives the coefficients in the basis $\prod_i\binom{l_i-1}{n_i}$. Each basis element has total degree $\sum n_i$ and nonzero leading coefficient, so the expansion is unique. Expand in ordinary monomials and restore the missing sixth exponent by homogeneity. The recalculation uses integer arithmetic with checked exact divisions.

[compare.py](compare.py) checks equality of all three maps from exponent six-tuples to nonzero coefficients, including the absence of extra terms. This tests the actual coefficients, beyond their signs and aggregate counts.

## Chronological convention and the upper bound

Write $r=\sqrt2$, $s=\sqrt{214-140r}$. In units of $T/32$ the first seven lengths are
$$
4-2r,\ 8-4r,\ 4-2r,\ 10-3r-s,\ 10-7r+s,\ -10+7r+s,\ -10+11r-s.
$$
Append the reverse **lengths**, using frames $I,X,I,Y,Z,Y,Z,I,X,I,X,Z,Y,Z$. All entries are positive by the rational enclosures in the code. The sum is 32. The scalar error for each ordered bath word is obtained by concatenating all chronological splits into intervals, including empty pieces. An interval of length $l$ contributes $l^k/k!$ times its $k$ conjugation signs. The factors $(-iT/32)^d$ are common at fixed degree $d$.

The matrix product writes the bath word in reverse chronological order, a bijection of the word list. For fixed letters the reversed Pauli product is the same in every split, apart from those signs. Modulo scalar phase Pauli multiplication is binary XOR with indices 0,1,2,3. Exactly 63 of the 84 words of lengths one through three have nonzero XOR. Their signed coefficients vanish in arithmetic on $1,r,s,rs$ using $r^2=2$ and $s^2=214-140r$. The remaining 21 are bath-only. No assertion about degree four is needed.
