# PC-90962 · Explicit frequency and perimeter bounds for oscillatory pipe flow

**Partial result for expert review**  
Zongzheng Zhang, Tsinghua University

For a bounded open convex section of area $\pi$, let $Q$ be the integral of the zero-boundary solution of $(-\Delta+i\omega)u=1$. Put $r=P/(2\pi)$, $d=r-1$ and $k=\sqrt\omega$. The comparison is of $|Q|$, with the modulus taken after integration. Every nondisk has a strictly smaller amplitude than the disk in the union below.

| Frequency | Sufficient condition |
|---|---|
| $0<\omega\le14$ | All convex sections |
| Every positive frequency | $r\ge1.055$ or $kd\ge1.25$ |
| $0<\omega\le576$ | $kd\ge0.285$ |
| $\omega\ge55$ | $r\ge1.030$ |
| $107\le\omega\le1156$ | $r\ge1.020$ |

These are sufficient bounds. For example, the table alone leaves $\omega=25$, $r=1.02$ undecided. No counterexample is claimed. Some additional classes are covered, including fourfold rotational symmetry through frequency 27 and all rotational orders at least five through frequency 49.

## Relationship to other work

- [Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090962/) and [proposal 8605](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605). Xinglang Zhang and Zhiqing Cui's [original manuscript](https://github.com/DelicateNorman/oscillatory-pipe-flow/blob/27eb01a073e0cf630e768f8ab5d37ce10a250b32/proof.tex) gives the three bounds $11/4$, $1.7$, $18$ in the first two rows. We use their formulation, the disk series and wall-distance identity.
- [Submission 9437](https://github.com/OpenRSI-Foundation/physics-commons/issues/9437) by the same authors gives existential near-disk and common high-frequency thresholds, with [a two-sided local estimate](https://github.com/DelicateNorman/pc-90962/blob/aa56c308ae9d377d6311d9f55a351a714814f9ec/submission/proof.md). I found it in the pre-submission check after preparing the research snapshot. Our first stability note overlaps this result. I make no priority claim for that part. The requested review concerns the explicit regions above and the additional mode classes.
- [Fragalà, Gazzola and Lamboley, Theorem 1](https://arxiv.org/abs/1112.5050v1), with $p=2$, supplies the sharp torsional bound used in the heat estimates.

## Reading guide

Read the papers as successive notes. Earlier ranges and statements about remaining cases in individual notes describe that stage. The table above incorporates the last refinements. Section and equation numbers are local to each note.

1. [Foundations, PDF](submission/output/pdf/PC-90962.pdf) and [Markdown](submission/proof.md). Sections 1 and 7 fix the notation and justify the distance identity for nonsmooth sections. The existence theorems overlap 9437.
2. [Explicit comparisons, PDF](submission/output/pdf/PC-90962-explicit.pdf). Start with [Sections 9–11](submission/global.md), [Section 12](submission/curvature.md) and [Appendix A](submission/conformal.md). These give the initial heat, geometric and conformal estimates. [Appendix B](submission/low.md) gives another low-frequency argument.
3. [Interacting modes and shape constraints, PDF](submission/output/pdf/PC-90962-multimode.pdf). [The phase test](submission/phase.md), [the translated Brownian hull](submission/heat_extra.md), [the triangular estimate](submission/coupling.md) and [the reciprocal-derivative test](submission/inverse.md) give the first row of the table. [Exit times](submission/tail.md) and [a common angular cover](submission/angles.md) give the other rows. The [simultaneous mode bound](submission/mixture.md), [rotational classes](submission/gaps.md) and [necessary conditions](submission/extremal.md) give separate results. The last note treats straight segments by averaged and one-sided conditions. Their exclusion is open.

## Reproduction

There is no official checking program. [Recorded outputs](check_output.txt) are local checks of the scalar inequalities and certificate data. The analytic arguments require mathematical review. No formal proof is claimed.

Using Python 3.12 with assertions enabled, install python-flint 0.9.0 and run the following commands from the repository root.

~~~sh
python -m pip install -r requirements.txt
python -I -B replay.py
~~~

The replay verifies file hashes and compares each of 13 deterministic outputs with its record. To run the separate floating-point consistency test, install NumPy and SciPy and run `python -I -B submission/check_shapes.py`. That diagnostic is not a proof step. The optional search programs require NumPy and SciPy and may overwrite candidate JSON files. They are unnecessary for verification. The optional print builds use pdfLaTeX, pypdf, ReportLab and Poppler.

[Work log](log.md) · [Redacted selection of timestamped tool events](trace/session.jsonl) · [Omissions](trace/manifest.json) · [Integrity manifest](SHA256SUMS)

OpenAI Codex with GPT-6 assisted the research, code, exposition and checks. Text and data are offered under CC BY 4.0 and code under Apache-2.0. Links to third-party material do not change its license.
