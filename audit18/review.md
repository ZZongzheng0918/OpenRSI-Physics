# Independent verification of PC-91374

I rederived the rate in [the manuscript](../phases18/solution.md) against the [problem statement](../problem.json). The proof gives the iterated limit for any fixed dimension and any fixed required silence probability strictly between zero and one. I found no missing hypothesis preventing this conclusion.

## Critical points

1. **Admissible strategies.** Purification and retaining the classical outcomes of intermediate measurements represent silence as the squared norm of an analytic vector polynomial. Every use contributes a nonnegative degree increment of at most one. The $N$-use argument requires only this forward-query model. An alternative lower bound in [the periodic proof, §2](circle.md) avoids the exceptional boundary set and the logarithmic submean step altogether. Taking $\delta=X/N$ in that bound recovers the same lower limit $p\exp(-2X/L_d)$.

2. **Existence at fixed $X$.** The replication argument handles the alias $q\theta=0\bmod 2\pi$ through a Dirichlet filter at a cost $d(q-1)$ photons. For $q|t|\le\pi$, the needed phase correction is at most $X/n-qX/N$, giving the stated cost in probability by telescoping. For $q|t|>\pi$ and wrapped phase below threshold, $q|\sin(t/2)|>1$ gives the other case. Quotient and remainder in $qn_j+r_j$ give an isometry even for a single occupation register. Taking the lower-limit subsequence in $n$ proves equality of the upper and lower limits separately for each strategy class.

3. **Frequency and total photon count.** On the line at height $y$, the integral of the modulus of each shifted Fourier integrand is bounded by $e^{y\xi+\lambda T}\pi/(1+y)$. The upward contour kills all negative frequencies and frequency zero. Absolute integrability of the joint product in $(t,x)$ follows by the unit-Jacobian substitution $y_j=t+x_j$. The reference frequency is exactly $T-\sum_{j=1}^d\xi_j$. There are $d+1$ factors of $1/(2\pi)$, including the outer integral, so no extra factor appears. The support is exactly constrained to the allowed simplex. Continuity and compact support suffice for the inverse transform.

4. **Stationary point.** The maximizer of the real part on the shifted line is unique, and the sign $\psi_b''(i)=-4b/(\pi(1+b^2)^2)$ gives strictly positive variances. The central bound also controls the second derivative of the scaled integrand. The integral of the exterior bound is $O((1+T)\sqrt{T}\exp(-cT))$. Thus the two integrations by parts control the tails of the transformed functions uniformly, without a positivity assumption on individual finite-$T$ Fourier coefficients. The independent coordinates give Jacobian $T^{d/2}$ against $d+1$ factors $T^{-1/2}$. The Gaussian product integral on the slice is $4^{-(d+1)}/\sqrt{2\pi\sum_j\sigma_j^2}$, the same for the absolute and signed integrals.

5. **Uniformity over all drift phases.** The step approximation of the compactly supported spectrum converges in $L^1$ at fixed $T$, bounding its inverse transform uniformly, including frequencies of order $1/h$. The product of sinc factors stays at least $(2/\pi)^d$ on the principal phase cube. At threshold equality, intervals touching at a single endpoint do not alter the boundary integral. The projection uses the conjugate of its displayed ket phases, so the signed amplitude is realized. Its origin probability tends to one as $T$ grows after the fixed-$T$ limit. The proof requires no uniform lattice approximation in growing $T$ for the stated problem.

## Independent calculation

[The periodic proof](circle.md) replaces the real-line transforms with power series and uses an exact total degree $N$ from the beginning. Its extra conclusions concern small fixed thresholds and joint limits. It uses the fixed-$X$ replication lemma for existence of the inner limit in the original question.

Run [check.py](check.py) with Python 3 from this directory. It uses the standard library. From the boundary indicator of a symmetric arc, the analytic function on the disk with real constant coefficient is
$$
 \psi_j(\zeta)=c_j/\pi+\frac2\pi\sum_{n\ge1}\sin(n c_j)\zeta^n/n.
$$
At radius $r=e^{-\eta}$ write $P_j(z)=f_j(rz)/f_j(r)$ using the disk coordinate. Then $zP_j'=P_j\sum_{n\ge1} B_nz^n$ with
$$
 B_n=2r^{2n}+2\lambda T r^n\sin(n c_j)/\pi .
$$
This gives a real triangular recurrence for the Taylor coefficients. Summing products on total degree $N$, with and without absolute values, tests normalization independently of any contour quadrature. The common scale removed from $F(0),W$ is $e^T R(i)^{d+1}$. The predicted leading term of both rescaled sums is $\eta/\sqrt{2\pi T\sum_j\sigma_j^2}$. For the drift test, the reference ratio $|R(t)|/R(i)$ has mean $1-r^2$ and maximum $(1+r)^2$. The column 'peak / bound' samples one signal at 80 angles from threshold to $\pi$ when $T<20$, divided by the resulting exact boundary bound. Larger $T$ would incur severe cancellation in double precision.

[Recorded output](results.txt) covers 15 checks of the boundary map and derivative identities plus 16 finite probes. All probe tests meet $p=1/2$. In dimension five at $T\approx12$ the absolute sum is only about 3.1 percent of its asymptotic approximation. An initial heuristic check requiring at least 10 percent failed on this example. There is no such finite-$T$ estimate in the theorem. The final script checks the required origin threshold directly and reports the ratios, which are close to each other even when far from one. These are floating-point diagnostics. Every global inequality and limiting assertion above has an analytic proof independent of them.
