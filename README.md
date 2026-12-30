# PC-91374 · Exact multiphase alarm exponent in every dimension

[Official question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091374/) · [Local problem record](problem.json) · [Proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/13471) · [Prior partial result](https://github.com/OpenRSI-Foundation/physics-commons/issues/13709)

**Full solution manuscript.** Both limits in the question exist. For every fixed integer $d\ge1$ and every fixed required probability $0<p<1$ of silence at zero, the answer for parallel probes and for arbitrary allowed strategies is
$$
\kappa_d = \frac{2}{\tan(du_d)+\cot u_d},\qquad
\cos(du_d)=\sqrt d\sin u_d,\quad 0<u_d<\frac{\pi}{2d}.
$$
The root is unique. The proposed formula and the upper bound are due to Huai-Ming Yu. The new matching construction uses $d+1$ one-sided Fourier factors, one for each arm, and restricts to the exact photon budget. The proof controls the normalization separately to preserve the required silence probability.

1. [Main proof](phases18/solution.md) covers the entire question in §§1–5, including the inner limit. In particular, $\kappa_3\approx0.450196464375$.
2. [A second proof on the unit circle](audit18/circle.md) gives a uniform finite-budget estimate, the fixed small-angle exponent and the simultaneous limit when $\delta\to0$ and $N\delta\to\infty$. It uses the same fixed-$X$ existence argument. The main theorem can be read independently of these extensions.
3. [Proof audit](audit18/review.md) and [computational notes](phases18/README.md) record the checks. The analytic proof does not rely on numerical optimization.

Run these optional checks from the repository root with Python 3.12.

~~~sh
python -I -B phases18/check.py
python -I -B phases18/illustrate.py
python -I -B audit18/check.py
~~~

## Earlier results

The earlier variational representation and threshold extensions below are separate arguments. The main proof establishes the value directly.

* [Proof](proof.md) gives the two directions and separates the two limiting procedures.
* [Moving thresholds](thresholds.md) extends the result to subexponential origin thresholds and subexponential false-alarm allowances.
* [Finite checks](check.py) reproduce [the output](results.txt) using Python 3.12 with assertions enabled, via `python -I -B check.py`. They cover illustrative finite identities only. No official checker exists for this expert-review problem.
* [Research notes](log.md) record dependencies, the failed numerical expectation and scope.

The proposal and Theorem C of the prior result are due to Huai-Ming Yu. The query amplitude reduction also appears in [the original proposal, Lemma 0](https://github.com/hmyuuu/OP/blob/7d74cfafb819b0ac37b64019867faa3536e70d6c/proposals/op-0083-multiphase-drift-alarm-exponent/sources.md). The new analytic arguments use elementary Fourier inversion, modulation, local Taylor expansion and the inverse function theorem. Written with OpenAI Codex assistance.
