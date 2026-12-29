# Research log for PC-91313

Zongzheng Zhang, Tsinghua University. Work assisted by OpenAI Codex and parallel research and review agents. All times below are UTC on 29 December 2026. This is a retrospective summary of the stored work. [Selected actual tool calls and results](trace/session.jsonl) retain their individual timestamps and include superseded experiments. See the [manifest](trace/manifest.json) for omissions and the limits of the record.

## Starting point

- [Proposal 12102](https://github.com/OpenRSI-Foundation/physics-commons/issues/12102), [acceptance as PC-91313](https://github.com/OpenRSI-Foundation/physics-commons/issues/12102#issuecomment-8175454713) and [research note by Xinglang Zhang and Zhiqing Cui](https://github.com/DelicateNorman/domino-spacing-wave/blob/07f3b973be54220ad4c3fae64e2cb280067dd684/proof.md). The earlier work gives the dense-limit formulation, the best constant spacing, and a local perturbation result. The proof here takes that dense limit as the problem.
- The first attempts eliminated the periodic energy using an integral inequality. They gave a short-period result and bounds near equilibrium. A pair of one-crossing envelopes and weighted time averages later gave a global bound above 0.9953. The two-moment relaxation in [the earlier comparison](domino9.md) showed why unconstrained mixtures of shapes could defeat that method.

## Discovery and verification

- 10:00–10:06. Numerical optimization with Python, NumPy and SciPy tested weighted norms and relaxations of the profile moments. Some relaxed states still gave negative margins. An early profile integral was corrected during this search. These floating-point tests do not supply inequalities in the proof.
- 10:06–10:10. A transport formulation retained the quantity attached to each past location. The square of that quantity in a weighted integral yields an exact derivative with a useful sign after projection. Optimizing polynomial storage terms and rounding the coefficients to seven decimal places gave the candidate used in the final proof. The center required its own verification because the desired inequality is exactly saturated at equilibrium.
- 10:10–10:18. Generated rational Bernstein bounds on the exterior box. Early attempts failed to certify some boxes. Adding constraints from single crossings even at unmatched mass resolved these obstructions. Removing the first-moment upper constraint made a trial fail again. The final verifier checks every proposed geometric exclusion in integer arithmetic.
- 11:03–11:16. Replaced a conservative scaled product test with direct arbitrary-precision integer cubes. This changed the tree from 75,675 to 75,655 nodes. The final run gives 14,115 strict Bernstein leaves, 23,687 exclusions and 26 transfers. The center check gives 197 patches. Recomputed the two envelope integrals and 840 directed roundings, and verified both changes of polynomial coordinates.
- During pre-submission review a differentiation error in the exposition was found. At fixed past position, differentiating $vg^2$ contributes $-v^2g^2$ from $v$ and $-4v^2g^2$ from $g^2$. The coefficient in $\dot K=J/p-5K_2$ is five. The initial main text and the old short-period appendix had printed six. Both were corrected, as was the corresponding conservative constant check. The normalized $V$ derivative, center polynomial and exterior net already used five. At uniform spacing $2/3-5(2/15)=0$. A separate rational check now reconstructs both polynomials from the unsimplified evolution equations and the proof coefficients on a full 420-node interpolation grid.

## Reproduction

Use Python 3.12 and Node.js. The complete command from this directory is

~~~text
python -I -B replay.py
~~~

This executes all six commands of [§6 of the full proof](profile11_full.md) in separate processes and checks their output against the stored transcripts. [Combined output](check_output.txt). There is no official checker for this expert-review problem. The finite checks supplement the analytic arguments in the main proof and its [center appendix](domino10_center.md). The earlier partial comparisons and the numerical fitting experiments are unnecessary for reproduction.
