# PC-90963 — research record

Times UTC. Public inputs and reproducible work only.

- 2026-12-26 14:59. Verified permanent entry PC-090963, status open, verification expert, in the current Physics Commons founding catalogue and matched the intake decision on issue 8626. No solution found in the official contributions data or by issue search. Read the original question, the references and Zhang and Cui's proof.md at commit 2195ca46b6c7ba6ada233d38b46ed7774d8d4cfe, especially §§3–7 and 10. Positive detuning adds a term of unfavorable sign to a dilation argument.
- 15:00. Use a local vertical field u to represent the open-water form and evaluate the derivative at the symmetry plane. The only potentially indefinite part of the center stress is 2 w'(0) h'(0), with h=w-w''. The edge supplies w(a)=1 and h(a)=1−ν. A direct maximum principle for the coupled equations is problematic because of the sign of the water forcing.
- 15:01. Separate the slow pole in a sine expansion on the strip. The denominator factors in the complex frequency strip via the divided difference of the inverse square root. A contour shift should make the rest exponentially small in the width. Trace energy bounds both the edge water error and the range of γ=1/p for which a crossing is possible.
- Approx. 15:02–15:09. Completed the proof of persistence for all positive detunings. Used the concentration estimate at a zero, the pole at k = iκ, the auxiliary function h and a contour shift to height 0.9. Obtained normalized central error <0.45 versus two leading terms >0.48. The center variation then rules out a return to nonnegative energy. Two independent AI checks of the argument examined the trace space, parity, regularity, signs, constants and contour.
- Approx. 15:10–15:13. Checked inequalities and polynomial identities using fractions, then tested transformed coefficients and residues on interior solutions with complex fast roots. Found public submission 9207 by Qingyun Qian when rechecking status after deriving the main theorem. It was posted at 15:00:35 UTC, before our written proof was complete. It uses rational approximations and reports persistence and sharp uniform necessary bounds. Read the fixed manuscript at 3b7c6d4c1501613d0b021fcfde1fe5c2387e4773 for comparison. No priority claim.
- Approx. 15:14–15:19. Extended the width variation to all t in (0,1] using the extra nonnegative exterior term. Derived the quadratic onset from the rank-one resolvent difference and proved the nonzero projection on the threshold channel. Used convergence to a one-edge minimum to characterize the critical material parameter, with two explicit bounds by completing squares.
- Approx. 15:20–15:22. Evaluated the center derivative of the full depth field by separating a Neumann lifting, then applying the same contour in the depth Hilbert space. Derived the leading coefficients for exponential convergence of both the frequency and the critical material curve. Two additional AI reviews checked the extensions. Clarified the Robin form domain, odd simplicity and fixed-parameter hypotheses.
- Approx. 15:23–15:25. Returned to the slope and water comparisons of the original problem note. Separating the free endpoint value in the mixed cosine basis gives exact sums for the comparison Gram entries. Two different length scales yield a detuning transition at 4ν^4 p^(3/2). An additional AI check reviewed the large- and small-wavenumber limits. Wrote out the limiting score and the endpoint qualifications.
- Approx. 15:26–15:28. Certified the two finite-width comparisons at p=10, ν=1/2, η=1/50 with rational arithmetic and infinite-tail estimates. Rebuilt the paper, inspected its 13 rendered pages and rechecked the official intake and submission threads. Issue 8626 has the explicit permanent-number acceptance. Issue 9207 shows needs-review, no-checker. Recorded the overlap and separate results in the manuscript and Chinese guide.
- 15:39–15:44. Reopened submission rules, the accepted entry and public issue status. At this check, the live contribution catalogue contained no accepted solution to this problem. Submission 9207 still awaited review. Separate AI audits checked Theorems 1–2, 2–5, and 6, including the sharp finite-width test. Clarified the variational eigenvector argument, edge trace and operator domains, the exterior limiting construction and the zero-extension restriction. Added the explicit implication from a strict score bound to a strictly positive minimum.
- 15:44–15:46. An independent ODE computation replaced the mode sums by the boundary equations for the comparison resolvents. It enclosed each score to within one unit in the eighteenth decimal place. Added a Robin spectral test and a soft-limit test by partial fractions. Both were consistent with the formulas. These are supplementary checks, with no claim of a general numerical proof.
- 15:47–15:49. Checked references and the revised 14-page PDF. Ran the official trace-format check on a selected set of 49 timestamped tool calls and 49 results. The manifest discloses omitted content. The check validates the format only.

The first archive replay caught an empty reference output for the ODE script. The program itself printed both certified intervals. The empty file was replaced with its captured output and the release was retested from a fresh archive.

## Reproduction commands

At the research stage the programs below were run in the manuscript directory. The same relative file layout is preserved under `submission/`.

```sh
python -I -B verify.py
python -I -B check_modes.py
python -I -B check_edges.py
python -I -B check_ode.py
python -I -B check_limits.py
python -I -B typeset.py
```

The normalized contour remainder is bounded by 2227/4950, below 0.45. All 40 sine coefficients and eight center derivatives agreed to absolute error below 1e-10. The mode-sum bounds with 4096 and 8192 terms gave the same outward-rounded millionths, 999998 to 999999 and 1000017 to 1000018. The separate ODE enclosures are in `submission/check_ode-output.txt`. The two supplementary diagnostics cover 20 spectral comparisons and 12 finite soft-plate cases.

Run `python -I -B replay.py` at the repository root to compare every recorded output. The trace was checked with `python pc_trace.py check trace` using the [official utility](https://openrsi.foundation/openrsi-physics/trace/pc_trace.py). The problem-specific tool excerpts in `trace/` include intermediate work and the comparison with the earlier submission. No scientific claims rely on accepting an AI review.
