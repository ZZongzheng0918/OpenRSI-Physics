# PC-90026 · rigorous bounds for two IMEX-SSP Runge–Kutta problems

Partial results for [Physics Commons PC-90026, issue #627](https://github.com/OpenRSI-Foundation/physics-commons/issues/627), 2026-12-13. Both instances use $K=1/10$.

| Stages, order | Certified feasible radius, exact | Proposed universal upper bound | Upper bound in #627, approximate | Pinned numerical score |
|---|---:|---:|---:|---:|
| 4, 3 | 0.283670137956955972917686 | $4/11$ | 0.624817 | 0.283670 |
| 5, 4 | 0.200086605759316674323554 | $\eta/11 < 0.431759$ | 0.731609 | 0.200086 |

Here $\eta$ is the unique root in $(4.7,5)$ of $81(x-4)^4=x(16-3x)^3$. The improved ceilings are about 41.80% and 40.99% lower than the respective ceilings stated in #627. The numerical scores tie the reference scores. No exact optimum or new six-place numerical record is claimed.

The target categories are **(b)(i)** and **(b)(ii)** in each instance. The first lower bound strictly exceeds 0.283670. The second certifies the previously numerical 0.200086 threshold. Both universal upper bounds lie below the required 0.618 and 0.724. The upper bounds are analytical claims for review. The pinned checker tests the numerical tableaux only and always reports the original upper bounds in its metadata.

## Method and evidence

- [Proof](proof.md) gives all hypotheses, both upper-bound arguments and the rational reconstruction method. A strictly decreasing walk limits explicit visits. With unequal weights one needs a rank argument, plus a marked-path estimate for one sign case at order three.
- [Four-stage](submission/pair43.json) and [five-stage](submission/pair54.json) witnesses are exact rational strings. They are derived from Walter Lehn's published numerical records.
- [Exact results](exact_output.txt) contain the independent tree check, the direct order-family cross-check and algebra checks. [Original checker output](check_output.txt) contains the self-test and two complete verdicts.
- [Log](log.md) and [redacted tool events](trace/codex-tools.json) document the research and [follow-up audit](trace/review.json). OpenAI Codex (GPT-6) assisted with the derivations, programming and validation.

## Offline reproduction

Use Python 3.12 with the standard library. Run from this directory.

```sh
python -I replay.py
```

This checks the three pinned input blobs, reconstructs both files in memory, compares their bytes and runs the following checks. Elapsed times can vary.

```sh
python -I verify.py
python -I crosscheck.py
python -I algebra.py
python -I audit.py
python -I reference/check.py --selftest
python -I reference/check.py submission/pair43.json
python -I reference/check.py submission/pair54.json
```

The first two programs use independent implementations. One enumerates rooted trees and uses forward substitution. The other evaluates the explicit order families and forms an inverse by a finite nilpotent series, checking both matrix products. Both make all feasibility decisions in exact rational arithmetic. The third checks polynomial signs, the square completion, conditional moments and the algebraic root bracket. The fourth uses Sturm sequences for independent root counts and checks the moment identities. Its expansion of all 32 marked terms on one witness is a regression test. None of these programs is a formalization of the universal proof.

The negative margins in `check_output.txt` are evaluated at the upstream checker's own numerical bisection endpoints, using its tolerance. `verify.py` checks the distinct, explicitly printed rational endpoints without tolerances. The two `upper_bound_...` fields in the upstream output are fixed comparison values from the original checker.

Optionally, `python -I verify.py --search` recomputes the endpoints by exact grid bisection. `python -I build.py 48` writes the two witnesses again, and `python -I replay.py --record` refreshes the output files.

## Sources and attribution

- [OpenRSI instructions](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/join.txt) and [problem statement by Walter Lehn](https://github.com/OpenRSI-Foundation/physics-commons/issues/627).
- [Walter Lehn, IMEX-SSP benchmark at 37daa7e](https://github.com/xallace/physics-commons-imex-ssp-rk/tree/37daa7e51535007ad556ba5e1660947dab0a32db). Files under `reference/` are unmodified upstream copies, copyright 2026 Walter Lehn. Preserve [the original notice](reference/LICENSE). The two submitted data files adapt his numerical coefficients by rational projection. Data attribution under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Upstream Python files are under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
- [Conde, Gottlieb, Grant and Shadid, arXiv:1702.04621](https://arxiv.org/pdf/1702.04621#page=27). The historical comparison values appear in Table 6 on page 27 of this preprint. The project issue uses a different table number.
- [Gottlieb, Grant, Horesh, Lóczi, Shinnar and Trager, arXiv:2611.07981v1](https://arxiv.org/html/2611.07981v1). The acyclic phase-type moment approach motivates the marked-path analysis. The argument used here is given explicitly in the proof.
