# Analytic steps and exact checks

All statements about arbitrary configurations use [proof.md](proof.md) or [capped.md](capped.md). The Python programs check finite identities with no numerical tolerances. There is no official checker for this problem.

| Step | Exact test | Analytic part |
|---|---|---|
| Main §1 | For guess $e_1$, [tensor_check.py](tensor_check.py) computes the Haar fourth moment with the extra index 1 on both sides. It compares against $(1+n_1)/6$ times the verified third moment, since $\Pi_3=10M_3$. | Unitary invariance takes any guess to $e_1$. Positivity and the simple largest eigenspace give the equality condition. |
| Main §2 | [verify.py](verify.py), kernel: all 324 entries of $CG=I$. Rows use the 18 monomials of degree $(2,1)$. The $-12$ term includes a norm squared on each input, and $G$ is the Haar Gram matrix. | Exactness of products implies the evaluation isometry and the rank of the complementary projection. |
| Main §2 | saturation: both masses, cap and count inequalities for $n\le20$. | A common orthogonal complement of two different rays has dimension one. The orthogonal-pair count uses $n\le20$ and must not be applied at 23. |
| Main §§3–4 | The diagonal sums for the symmetric block are all nonzero and $17/18>1/2$. | Reality of the Gram matrix, interpolation of the determinant, simultaneous changes of basis, factorization and the Haar contradiction are proved analytically. |
| Main §5 | attainment: all 100 multi-index pairs and 210 distinct-ray comparisons in the cyclotomic field. | The displayed phase-sum proof supplies the 21-ray example independently. |
| Supplement | characters: all 66 differences of the twelve indices. | Fourier isolation and the conditional argument cover both nonsingular and singular Gram blocks. |
| Both examples | [tensor_check.py](tensor_check.py) generates the rays afresh in $\mathbb Q(\sqrt2,\sqrt3,i)$, using three bits for the three generators. Multiplication of shared bits contributes $2,3,-1$ respectively. Checks positivity, mass, norms, cap, pairwise distinctness, and all $27^2$ ordered tensor entries in each case. | A vector of squared norm $d$ contributes its unnormalized outer tensor divided by $d^3$. Equal index multisets give $\alpha!/60$ and different multisets give zero. |

A negative control rotates only the first edge of the 23-point example by changing the sign of coordinate one on it. All squared moduli are preserved. The code requires the first failure to be the matrix entry comparing the first and third pure cubes. This tests sensitivity to the relative phase of the cancelling terms.

Run both programs in the order in [README.md](README.md) and compare with [check_output.txt](check_output.txt).
