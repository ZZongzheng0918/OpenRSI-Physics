# PC-091312 · The two-gap Landauer limit

**Full solution candidate, local research draft.** An exact variational formula for $\lim_{n\to\infty} L_2(n)$, for arbitrary allowed gap sequences and joint unitaries. The [official statement](problem.json) explicitly accepts a size-independent variational characterization. Equation (4) contains only three integer parameters, four real parameters and an explicit integral. The infimum defines one number. Attainment and a decimal value for the optimum are not claimed.

## Reading order

1. [Main theorem and proof](SOLUTION.md). Section 1 gives the answer. Sections 2–3 prove compactness and the rational lower bound. Sections 4–5 prove realization and treat the irrational direction.
2. [Sorting estimate](periodic5_rank.md) and [flux limit](periodic5_flux.md) justify the upper construction even with ties, near-zero gaps and unbounded Gibbs tails in standardized coordinates.
3. [Stationary rearrangement](transport5.md) and [density lemmas](density5.md) close the comparison for irrational directions, using the same infimum as in the rational case.
4. [Quantitative corollary](upper5.md). A separate example proves $L_2(\infty)<1.110664569$. The number is an upper bound only.
5. [Research record, source and limitations](log.md).

## Reproduction

Use standard Python 3.12, without dependencies or network access.

~~~sh
python -I -B periodic5_check.py
python -I -B density5_check.py
python -I -B transport5_check.py
python -I -B bound5.py
python -I -B heat5_check.py
~~~

The formula and convergence have analytic proofs. Only the optional strict numerical upper bound uses a rational computation. The [rank and flux](periodic5_check.txt) and [heat](heat5_check.txt) tests combine exact integer counts with numerical integrals or probabilities. [Density](density5_check.txt) and [finite transport](transport5_check.txt) are exact finite regression tests. [Upper bound](bound5.txt) reports outward-rounded rational inequalities. No extrapolation from these finite tests is used to identify the limit.
