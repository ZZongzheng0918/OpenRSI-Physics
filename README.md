# PC-091312 · The two-gap Landauer limit

**Full solution claim for [PC-91312](https://github.com/OpenRSI-Foundation/physics-commons/issues/12090).** An exact variational formula for $\lim_{n\to\infty} L_2(n)$, for arbitrary allowed gap sequences and joint unitaries. The [official statement](problem.json) explicitly accepts a size-independent variational characterization. Equation (4) contains only three integer parameters, four real parameters and an explicit integral. The infimum defines one number. Attainment and a decimal value for the optimum are not claimed.

## Reading order

1. [Main theorem and proof](SOLUTION.md). Section 1 gives the answer. Sections 2–3 prove compactness and the rational lower bound. Sections 4–5 prove realization and treat the irrational direction.
2. [Sorting estimate](periodic5_rank.md) and [flux limit](periodic5_flux.md) justify the upper construction even with ties, near-zero gaps and unbounded Gibbs tails in standardized coordinates.
3. [Stationary rearrangement](transport5.md) and [density lemmas](density5.md) close the comparison for irrational directions, using the same infimum as in the rational case.
4. [Quantitative corollary](upper5.md). Two independent rational calculations certify $L_2(\infty)<1.110664569$. The second sharpens it to $L_2(\infty)<1.110664531759$. The number is an upper bound only.
5. [Proof and certificate audit](AUDIT.md), [research record](log.md) and [selected research events](trace/session.jsonl) with [scope of the selection](trace/manifest.json).

The problem and initial fluctuation and sorting bounds are due to Xinglang Zhang and Zhiqing Cui in [their proposal note](https://github.com/DelicateNorman/two-gap-erasure/blob/80aab1cfa836b08a02a11ab8c29e885b3fd8df29/proof.md). The new comparison uses the limiting integer lattice, transport at prescribed signed mass flux and realization by fixed templates. The numerical corollary is optional. The `sources` field in `problem.json` is the problem catalogue’s original background bibliography. The proof here relies on the problem statement and the linked proposal note.

## Reproduction

Run the following command from this directory with standard Python 3.12. No dependencies or network access are required. The script compares with the saved outputs and never overwrites them.

~~~sh
python -I -B replay.py
~~~

Individual commands follow.

~~~sh
python -I -B periodic5_check.py
python -I -B density5_check.py
python -I -B transport5_check.py
python -I -B bound5.py
python -I -B heat5_check.py
python -I -B independent6.py
python -I -B bridge6.py
~~~

The formula and convergence have analytic proofs. The quantitative upper estimate has rational certificates. The [rank and flux](periodic5_check.txt) and [heat](heat5_check.txt) tests combine exact integer counts with numerical integrals or probabilities. [Density](density5_check.txt) and [finite transport](transport5_check.txt) are exact finite regression tests. [Upper bound](bound5.txt) reports outward-rounded rational inequalities. The [second certificate](independent6.txt) uses real polynomial moments and also checks a separate finite-size feasibility inequality. [Bridge diagnostics](bridge6.txt) compare the raw flux, Fourier expression and rank-interval integrals and include negative controls. No extrapolation from these finite tests is used to identify the limit. There is no official checker for this problem.
