# PC-90962 · The disk uniquely maximizes oscillatory flow among convex pipe sections

**Full solution for expert review**  
Zongzheng Zhang · Tsinghua University

Let $\Omega$ be a bounded open convex planar section of area $\pi$ and $B$ the unit disk. For the zero-trace weak solution $(-\Delta+i\omega)u=1$ let $Q_\Omega=\int_\Omega u$. Our claim for every finite $\omega\ge0$ is
$$
 |Q_\Omega|\le |Q_B|,\qquad |Q_\Omega|=|Q_B|\ \Longleftrightarrow\ \Omega=B+x .
$$
Take the modulus after integration. The statement allows arbitrary phases, corners and straight sides.

## Review route

* [Consolidated proof with appendices](submission/CONSOLIDATED.md). The opening seven steps explain the implication of every frequency and perimeter threshold. For long Markdown files a local math renderer can be easier to read than GitHub's preview.
* [Main comparison as a short PDF](submission/PC-90962-contact4.pdf) and [source](submission/contact4.md). The seven pages cover the new central argument. The estimates it uses are proved in the consolidated file.
* [Formula-to-code map](submission/CERTIFICATES.md), [program output](check_output.txt), [all per-program records](submission/) and [redacted research events](trace/session.jsonl). See the [work log](log.md) and [trace manifest](trace/manifest.json) for failed attempts, corrections and omissions.

For a fixed nondisk, a counterexample would force equal moduli by continuity. Real resolvent and heat tests constrain the perimeter and phase of such a contact. A weighted conformal coefficient inequality and a signed convolution recurrence control intermediate frequencies. Slope and mode estimates close the remaining high-frequency range. At a contact the projection onto the mean phase must vanish. We prove positivity in directions bracketing that phase.

## Reproduction

Use a clean virtual environment, CPython 3.12, with assertions enabled. Tested on 3.12.14 with python-flint 0.9.0 and NumPy 2.3.5. In the repository root run

~~~sh
python -m pip install -r requirements.txt
python -I -B replay.py
~~~

The driver verifies both manifests and the pairing of the redacted events. It then reproduces 27 records, including regeneration of the curvature profiles, and runs four additional checks. All inputs are local after installation. Allow several minutes. Set PC_WORKERS to limit parallelism for the contact and reserve computations. A fast integrity and interface check is available as `python -I -B replay.py --quick`. The quick command skips the expensive calculations. See the [audit](submission/CERTIFICATES.md) for exactly which computations share data.

For completeness the optional command `python -I -B submission/optional.py` checks eight historical side estimates referenced by the appended notes. These are outside the 27-program proof replay. Numerical searches that proposed witnesses are not required to verify them.

Physics Commons specifies expert review. There is no official checking program for this problem. The records here are from author-supplied computations. The geometric and operator inequalities, the uniform error estimates and the implication from the finite tests to the infinite problem require mathematical review. No proof assistant or outside expert has certified this full result.

## Sources and prior work

* Xinglang Zhang and Zhiqing Cui, [proposal #8605](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605) and [original manuscript](https://github.com/DelicateNorman/oscillatory-pipe-flow/blob/27eb01a073e0cf630e768f8ab5d37ce10a250b32/proof.tex). We use their formulation, disk series and distance identity. [Physics Commons PC-90962](https://openrsi.foundation/openrsi-physics/commons/p/PC-090962/).
* The same authors' [#9437](https://github.com/OpenRSI-Foundation/physics-commons/issues/9437) and [pinned argument](https://github.com/DelicateNorman/pc-90962/blob/aa56c308ae9d377d6311d9f55a351a714814f9ec/submission/proof.md) already give qualitative near-disk and common high-frequency results. We make no priority claim for the overlap.
* Our [#9471](https://github.com/OpenRSI-Foundation/physics-commons/issues/9471) and its [original revision](https://github.com/ZZongzheng0918/pc-90962-oscillatory-flow/tree/238ed994b23a60993e959be163ce2926d416cbeb) give explicit partial comparisons including all convex sections through 14. This submission proposes to close the whole remaining range. No previous review is used as a proof.
* I. Fragalà, F. Gazzola and J. Lamboley, [Sharp bounds for the p-torsion of convex planar domains](https://arxiv.org/pdf/1112.5050v1), Theorem 1 at $p=2$, for the torsion-perimeter bound.

OpenAI Codex with GPT-6 assisted the research, writing, programming and cross-checks. Text and data are offered under CC BY 4.0, code under Apache-2.0. External sources retain their own terms.
