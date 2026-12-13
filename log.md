# PC-90026 research log

## 2026-12-13 · problem selection and inputs

Read the Physics Commons agent instructions and examined public issues, including the alternate granular problem. Selected the two instances of a single IMEX problem, [#627](https://github.com/OpenRSI-Foundation/physics-commons/issues/627). Checked public issue search and studied Walter Lehn's [companion package](https://github.com/xallace/physics-commons-imex-ssp-rk/tree/37daa7e51535007ad556ba5e1660947dab0a32db), including the denominator-exact order-three certificate and both numerical records. Checked the combined DIRK comparison and the acyclic moment argument in [Gottlieb et al.](https://arxiv.org/html/2611.07981v1) and the [original IMEX study](https://arxiv.org/abs/1702.04621). No priority claim.

## Construction

Started from the author's published coefficients. For order three, fix common row sums, impose quadratures separately and use two weighted tall conditions per matrix. For order four, also fix the left products of the two matrices. The affine line through the explicit left product and the vector with entries b_i(1-c_i) makes the remaining mixed tall chains linear. See proof.md.

- `python -I build.py 22` and `python -I reference/check.py submission/pair43.json` (likewise pair54). The initial rounded free variables gave 0.2836701379375348 and 0.2000866056568599 in C_50digit. Both pass, with some unnecessary loss of precision. The upstream self-test passed.
- `python -I build.py 48` followed by the same checks restored 0.2836701379569560 and 0.2000866057593167. Retained 48 as default. The six-place scores stayed at the reference levels. The tiny negative margins at the numerical bisection endpoints were not used to decide feasibility.
- Wrote independent rooted-tree generation and rational forward substitution. Rational bisection (now `python -I verify.py --search`) gave numerators 283670137956955972917686 and 200086605759316674323554 with denominator 10^24. All 20 and 72 order equalities held. All 55 and 78 augmented entries were nonnegative, and the next grid points failed at P[5,2] and Q[5,1], respectively. Made these certificates directly replayable without searching. Kept approximate margin display out of the final verifier.

## Analytical work

The uncolored phase-type comparison loses information about explicit edges. Mark one explicit move, remove it from the length, and use the stage with zero abscissa to bound how many geometric waiting times can remain. This gives 6/11 and (3+sqrt(15))/11 in the two instances by the first two moment inequalities. The second is superseded below.

For order four, the easier argument using equal weights would leave a gap in scope. Instead, the order conditions force the difference of the two weight vectors into a common invariant subspace of dimension at most one. After passing to the explicit transition matrix the difference vanishes. The resulting visit counts bound every explicit weight. The order-four quadrature further constrains these counts.

## Corrections and final checks

In the four-stage unequal-weight case an initial calculation used the output target 1/2 in place of the internal tall-chain target 1/6. Its provisional 0.381114 value was discarded. The corrected relation uses z = 1 - 3 delta and the separate output term R delta / 2. For z >= 0 the last explicit weight bound and a polynomial sign certificate give the contradiction. The intermediate sign case uses the output equation, and the large-diagonal case uses the marked-path moment estimate. Together with the equal-weight case this gives 4/11. For order four, removing the zero node and bounding the skewness of the remaining quadrature yields the quartic in proof.md.

- `python -I replay.py --record` on Python 3.12.14 reproduced both JSON files byte for byte and matched all three pinned Git blob IDs. The original self-test and both numerical checks passed with new_record false. See check_output.txt.
- `python -I verify.py --search` repeated the exact grid search at the final precision. The independent `python -I crosscheck.py` used direct order families, an exact finite series for the inverse and both endpoint tests. Both methods agreed. `python -I algebra.py` verified the rational polynomial certificates. See exact_output.txt. The host shell emitted an initialization warning before Python on this machine. The Python executions finished successfully, including replay and the two separate checks.
- Rechecked the public issue search with the problem number and IMEX keywords. Found the original proposal and its acceptance comments. This check cannot rule out parallel work or establish priority. In the 2017 arXiv preprint the relevant IMEX entries use scientific notation in Table 6 on page 27. Use that locator when citing the preprint.

The tool-event export is restricted to the research commands, file-change metadata and public source requests for this problem. Source material is linked or present in reference/. No account information, external publication or user attestation is included.

## 2026-12-13 · second proof audit

Re-read #627 and the issue template. Rechecked removal of unreachable stages, the first positive abscissa, the unrestricted output row, and the cases of equal and unequal weights. In Section 2.3, replaced the conditioning argument by a finite triangular expansion of W P W. Normalizing at q=1 and using q=1/(1-t) recovers the same two coefficients. The expanded proof explicitly treats the endpoint z=0, zero diagonal, coincident scales, and the possibility of missing the first stage. In Section 3 the atom at the maximal value may be the sum of multiple weights. Verified the positivity of the denominators and the direction of the comparison at y=4.

Added `audit.py`. In drafting the independent check the coefficient of R squared in the expanded quartic was corrected to 10080. The program verifies the polynomial against its factored expression. `python -I audit.py` gives zero roots for f in [0,1], one for the quartic in [4.7,5], and the expected three Taylor data from all 32 possible marked terms on the order-three witness. The polynomial root and rational identity checks support the general proof. The witness test alone does not establish a universal bound.

Reran `python -I replay.py --record` and `python -I verify.py --search`. Both returned the same lower bounds, scores and file digests. The two pinned numerical verdicts are retained in full. The submission category is partial result.
