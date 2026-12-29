# PC-91294 · Recovery on summable positive supports

**Partial result.** Suppose the two even spectral probabilities satisfy
$$
 \sum_{j=1}^2 \sum_{b>0,\ b\in\operatorname{supp}\mu_j} b<\infty.
$$
Each distinct location counts once per channel, regardless of its probability. Then the exact dead-time scan identifies the unordered pair among all admissible even probability laws. The competing laws need no prior support condition. Coinciding lines, equal offsets and masses at zero are allowed. The new scope includes infinite supports accumulating at zero such as $b_j=j^{-2}$.

The [original question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091294/) allows arbitrary continuous measures and mixtures. This theorem leaves nonsummable reference supports open. It gives no stability guarantee for noisy scans.

## Proof route

1. [Reduction](reduction.md) passes from the observed rates to a product of entire determinants. Growth on the imaginary axis forces summability for every competitor. Section 4 also proves the last step once the sum of the laws is known.
2. [Rows](rows.md) recovers the multiset of positive radii and offsets from the zeros in the right half-plane. Coinciding rows are counted with multiplicity.
3. [Matrix lemmas](matrix.md) derive the endpoint bounds and local determinant expansions. Retained equation numbers are used by the next file.
4. [Main proof](proof.md) selects a common sequence of scales, controls the strip and compares the actual zero samples, including resonances. It recovers the single-line masses needed to identify the sum and finishes by the trace argument.

The finite-support identification theorem, including collisions, is due to [Xinglang Zhang and Zhiqing Cui, #11318](https://github.com/OpenRSI-Foundation/physics-commons/issues/11318), [supporting proof §§12–19](https://github.com/DelicateNorman/dead-time-spectrum-pair/blob/4f92c063215b8b2f6ddc10fa30c1de5d82b12442/proof.md). The finite case is invoked here. [Ma, #13040](https://github.com/OpenRSI-Foundation/physics-commons/issues/13040) gives a separate crossing and saturation criterion. No crossing saturation is assumed in the present theorem.

## Reproducing the checks

Use a Python 3.12 environment with the pinned dependency for the numerical illustration.

~~~text
python -m pip install -r requirements.txt
python -I -B replay.py
~~~

The driver runs four scripts and compares their console output with [the reference transcript](check_output.txt). To omit the numerical illustration, run the first three files individually with Python 3.12 and the same flags. They need only the standard library.

| File | Scope |
|---|---|
| [audit_check.py](audit_check.py) | Independent exact binomial integrations for the known-sum coefficient and Cauchy projection residuals on a rational grid. |
| [spectral21_check.py](spectral21_check.py) | Finite Cauchy, adjugate, Schur and interpolation identities, plus some regression checks of auxiliary constants. |
| [spectral21_all_check.py](spectral21_all_check.py) | Differentiated inverse identities, confluent sample determinants including resonances, and scale factors. |
| [gmore94_check.py](gmore94_check.py) | Auxiliary high-precision illustrations of growth, endpoints and a trace calculation. The numerical examples are independent of the proof. |

The infinite-dimensional and limiting arguments are analytic. Finite consistency tests do not certify them. The project lists expert verification.

[Problem excerpt from the official catalogue](problem.json) · [Research record](log.md) · [Selected redacted events](trace/session.jsonl) · [Coverage and exclusions](trace/manifest.json).

Zongzheng Zhang, Tsinghua University. Research and checks assisted by OpenAI Codex with GPT-6. Original text and data CC BY 4.0, code Apache-2.0. Cited work remains credited to its authors.
