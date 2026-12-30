# PC-91374 · Local result for the multiphase alarm problem

[Official question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091374/) · [Local problem record](problem.json) · [Proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/13471) · [Prior partial result](https://github.com/OpenRSI-Foundation/physics-commons/issues/13709)

**Partial result, pending independent review.** Both limits exist under the prescribed half-silence condition. The exponent is independent of the fixed silence probability in $(0,1)$ and identical for parallel and adaptive strategies. A Fourier variational formula gives its value without either limit. The identity with $2/L_d$ for $d\ge3$ remains unresolved.

* [Proof](proof.md) gives the two directions and separates the two limiting procedures.
* [Moving thresholds](thresholds.md) extends the result to subexponential origin thresholds and subexponential false-alarm allowances.
* [Finite checks](check.py) reproduce [the output](results.txt) using Python 3.12 with assertions enabled, via `python -I -B check.py`. They cover illustrative finite identities only. No official checker exists for this expert-review problem.
* [Research notes](log.md) record dependencies, the failed numerical expectation and scope.

The proposal and Theorem C of the prior result are due to Huai-Ming Yu. The query amplitude reduction also appears in [the original proposal, Lemma 0](https://github.com/hmyuuu/OP/blob/7d74cfafb819b0ac37b64019867faa3536e70d6c/proposals/op-0083-multiphase-drift-alarm-exponent/sources.md). The new analytic arguments use elementary Fourier inversion, modulation, local Taylor expansion and the inverse function theorem. Written with OpenAI Codex assistance.
