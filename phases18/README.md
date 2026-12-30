# PC-91374 · Exact analytic rate for every number of arms

**Local full-solution candidate.** Read [solution.md](solution.md) for the proof, including the regular-curve obstruction due to Huai-Ming Yu. The matching construction works by placing $d+1$ analytic windows on a common line and restricting their spectra to total frequency $T$. Every drift of size $L_d$ separates one window from that of the reference. A contour shift and a Gaussian calculation on the frequency slice keep the probability of silence at the origin arbitrarily close to one. The sinc estimate in §5 takes care of every phase in the finite experiment, including distant phases.

The [optional Cauchy argument](curves.md) establishes optimality over all cotangent covering patterns. The proof of the main theorem is entirely analytic. No numerical optimum enters the exponent. The finite checks do not certify infinite limiting arguments.

From this folder with Python 3.12 and assertions enabled run

~~~sh
python -I -B check.py
~~~

[Recorded output](results.txt). The script brackets $\tan u$ via integer powers of $1+i\tan u$, checks saddle identities and checks the occupation encoding on finite grids. In particular $0.450196464374565513\le\kappa_3\le0.450196464374565514$.

An [optional NumPy script](illustrate.py) illustrates the normalizing constants by an unvalidated FFT quadrature. Run it with the same flags to compare to [illustration.txt](illustration.txt). Values rounded to one there are floating-point approximations.

## Research record

On 30 December 2026 UTC, I reviewed the official statement, [Yu's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/13471), [Yu's partial result](https://github.com/OpenRSI-Foundation/physics-commons/issues/13709) and the [earlier local note](../proof.md). The cotangent representation separates the curve into differences of Cauchy variables. The marginal tail probabilities add to one at the proposed interval widths. This led to replacing the real indicators by analytic functions with those indicators as boundary real parts. Initially a peak shift and smoothing as in the earlier note appeared necessary. Shifting each Fourier integral to height one instead gave an exact cancellation of the linear frequency factors on the slice. The direct two-derivative bound then supplied convergence of the absolute Fourier mass and avoided the need for a peak shift. A subsequent check added the joint occupation encoding in §2 and explicit Gaussian constant in §4.

Research and verification assisted by OpenAI Codex. This folder is a local draft pending review.
