# PC-90963 · Widening a floating elastic strip preserves an odd guided wave

**Zongzheng Zhang** · Tsinghua University  
[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90963) · [Proof, PDF](submission/output/pdf/PC-90963.pdf) · [Proof, Markdown](submission/proof.md) · [Review guide](review.md) · [Work log](log.md) · [Trace manifest](trace/manifest.json)

**Full solution for review.** Widening cannot switch off an existing antisymmetric guided mode in the stated deep-water model. Fix $p>0$, $0<\nu\le1/2$, $0<\eta<1$ and allow the frequency to adjust. The possible half-widths are empty or form $(a_*,\infty)$. In the latter case the odd eigenvalue decreases strictly and its gap below the radiation threshold opens quadratically.

The proof uses the exact depth field. A variation at the center reduces the sign of a width derivative to two plate derivatives and a nonpositive field contribution. A contour shift controls both derivatives even arbitrarily close to onset. The first five sections answer the entire problem. Sections 6–10 also give a criterion for a fixed material, the leading exponential approach to a single edge and a transition law for soft plates. In particular $\eta_c(p,\nu)\sim4\nu^4p^{3/2}$ as $p\downarrow0$ at fixed $\nu$.

## Relation to prior work

- [Xinglang Zhang and Zhiqing Cui, problem and prior results](https://github.com/OpenRSI-Foundation/physics-commons/issues/8626) and [pinned technical note](https://github.com/DelicateNorman/ice-strip/blob/2195ca46b6c7ba6ada233d38b46ed7774d8d4cfe/proof.md). We use their model, variational criterion, parity count and slope comparison. Their soft-plate formula is the zero-detuning limit of our transition law.
- [Qingyun Qian, submission 9207](https://github.com/OpenRSI-Foundation/physics-commons/issues/9207) and [pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/3b7c6d4c1501613d0b021fcfde1fe5c2387e4773/problems/PC-90963-floating-strip-guided-wave/proof.md). The persistence conclusion overlaps. That submission also gives a stronger uniform width bound and the universal detuning obstruction. We saw it after deriving the central contour proof and before the extensions. We make no claim to priority.
- Background in [Porter (2018)](https://doi.org/10.1093/qjmam/hby014) and [Zeng, Korobkin, Ni and Xue (2021)](https://doi.org/10.1017/jfm.2021.335). The latter studies a related geometry. No numerical observation from these papers is used as a lemma.

## Reproduce

The proof is analytic. [Checker status](check_output.txt) explains the expert-review route. Python 3.10 or newer without optimization suffices for all the exact checks. From the repository root run

```sh
python -I -B replay.py --exact
```

For the numerical diagnostics, install NumPy and SciPy in a compatible environment. The reference run used CPython 3.12.14 with the versions in [requirements.txt](requirements.txt).

```sh
python -m pip install -r requirements.txt
python -I -B replay.py
```

The runner verifies the file manifest, reruns each script and compares its output with the included text. Neither a GPU nor a network connection is needed for the tests after installing the dependencies. The optional PDF build uses pdfLaTeX, Poppler, pypdf and ReportLab. To rebuild, run `python submission/typeset.py` in a separate copy as PDF metadata can change the checksum.

| Script | Scope |
| --- | --- |
| [verify.py](submission/verify.py) | Exact bounds and finite-grid polynomial identities for the contour proof |
| [check_edges.py](submission/check_edges.py) | Certified inequalities from mode sums with explicit tails |
| [check_ode.py](submission/check_ode.py) | Independent certified inequalities from an interval matrix exponential |
| [check_modes.py](submission/check_modes.py) | Floating-point interior transform tests, without exterior matching |
| [check_limits.py](submission/check_limits.py) | Floating-point Robin and soft-limit tests |

For $p=10,\ \nu=1/2,\ \eta=1/50$ both certified methods give $8.183<a_*<8.207$. These are dimensionless half-widths.

## Provenance

The work used OpenAI Codex with GPT-6 for research, derivation, draft preparation, independent AI checks and computation. The [redacted event selection](trace/session.jsonl) preserves timestamps, intermediate drafts, tests and selected outputs. See the manifest for omissions. Draft events may contain preliminary results. Use the version of the proof in this repository for review.
