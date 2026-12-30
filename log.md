# Research record

2026-12-30 UTC. Local exploration of PC-91374. Public material read was the official entry, proposal #13471 and its sources note, plus #13709 and the proof at its fixed revision linked from the README.

1. Compared the fixed-threshold question with Huai-Ming Yu's Theorem C. Its binomial repetition loses a fixed exponent fraction for fixed nonzero false-alarm tolerance. The prior note explicitly leaves equality of the rates open.
2. Derived integer repetition of queries and a separate Dirichlet occupation test on each arm to resolve aliases. The inner fixed-product limit then follows by Lipschitz stability and padding.
3. Investigated the Fourier coefficient cost for powers of a peaked amplitude. The signed case is essential because replacing coefficients by their absolute values can destroy tail cancellation. A smooth compact spectral regularization, recentering, and conjugate reflection reduce the problem to real signed densities. A Gaussian limit with an integrable Fourier-inversion bound gives convergence of coefficient norms. This leads to the two directions of formula (1).
4. The exact example with coefficients (8,9,-1)/16 shows why monotonicity or a guessed convergence speed cannot replace that proof. The initial test guessed that the error after 512 powers and three coordinates was below 10^-9. It failed. The exact computation gives origin silence between 0.999273382340 and 0.999273382341 and the regression now checks only the verified level 0.999. All finite tests passed. These numbers play no role in the theorem.
5. Tilting around the mean upgrades the convergence to exponential for each fixed regularized density, without a numerical rate uniform over all such densities. A second choice of localization window gives the moving-threshold extension.

The limits and strategy reduction are the results under review. There is no proposal to claim the conjectured trigonometric constant from these tests.
