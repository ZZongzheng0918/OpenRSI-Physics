# PC-90024 · Rolling–sliding shakedown within 0.30%

**Zongzheng Zhang · Tsinghua University**

Computer-assisted solution proposed for review against criterion (c) of [Walter Lehn's problem #609](https://github.com/OpenRSI-Foundation/physics-commons/issues/609). The pressure ratio is the peak contact pressure divided by the shear yield strength. The stated problem asks for the static continuum supremum in the full weak residual class. It accepts two-sided bounds within 0.5%.

| Friction | Proposed lower | Proposed upper | Relative width, rounded up | Original checker score |
|---|---:|---:|---:|---:|
| 0.20 | [4.3044](submission/mu020.json) | [4.31730](spline/b020.json) | 0.29970% | 4.304708 |
| 0.22 | [4.1682](submission/mu022.json) | [4.18070](spline/b022.json) | 0.29989% | 4.168549 |

[Proof](proof.md) · [Source replay](records/replay.log) · [Independent formula checks and negative controls](records/diagnostics.log) · [Original verdicts](check_output.txt) · [Work log](log.md) · [Redacted trajectory](trace/README.md)

The lower fields combine 495 analytic modes, satisfying equilibrium and the free boundary by construction. An adaptive calculation bounds stress throughout the half-space, including the rim, tail and unloaded limit. The upper certificate uses one rolling velocity and a transverse stream function. All three weak equilibrium equations then constrain the residual. Completing a weighted square gives a pointwise obstruction with a strictly positive integrated lower endpoint for each proposed upper load.

The claims concern a prescribed accuracy. The exact optimum, its attainment and equivalence to physical evolution on an infinite track remain outside the result. The grid scores separately address criterion (a). These numbers are not component design limits.

## Reproduce both continuum inequalities

Use CPython 3.12 and a strict binary64 C++17 compiler. The tested system is Windows x86-64 with Python 3.12.14 and the Zig 0.13.0 Clang driver. Section 8 of [proof.md](proof.md) spells out the arithmetic assumptions. No packages beyond the Python standard library are needed for this replay. With `zig` on PATH, from the repository root run

```sh
python -I -B verify_all.py --zig zig --jobs 6 --opt 2
```

The program creates a temporary directory, regenerates both polynomial tables from each pair of frozen witnesses, compiles the two C++ programs, and checks all blocks. No stored binary, optimization result other than the witnesses, or precomputed verdict is trusted. Require a zero exit status, all four `PASS` messages and `REPLAY COMPLETE both`. The printed relative widths are exact fractions. [Recorded runs](records/build) include every block. Use `--records NEW_DIRECTORY` to retain a fresh set. For less memory use `--jobs 1`. Options `--side lower` and `--side upper` run the arguments separately. The default compilation uses `--opt 3`. A compatible GCC or Clang driver may also be specified with `--cxx g++` without `--zig`, subject to the same arithmetic assumptions. The complete recorded bound replay used Zig.

The only claimed upper bounds are those checked against `spline/b020.json` and `spline/b022.json`. A positive integral sum in [cert.py](spline/cert.py) proves the sign in Section 2. A negative sum is inconclusive. [batch.py](tight/batch.py) fails on an unresolved lower box. The coarse grid and the finite optimization never decide either sign.

## Reproduce the finite scores and diagnostics

Use the [pinned upstream package](https://github.com/xallace/physics-commons-h3d-shakedown/tree/d36b78ed5fb80f49972d19d1587e6fc4062cd519). Its original checker SHA-256 is `9e1fee98b73671fca057739ff40b91b28276e3aa3deaa5eb00385d48f15961a0`. With NumPy 2.3.5 for the checker and SciPy 1.18.1 for the optional probes run

```sh
git clone https://github.com/xallace/physics-commons-h3d-shakedown.git reference
git -C reference checkout --detach d36b78ed5fb80f49972d19d1587e6fc4062cd519
python -I -B reference/check.py --selftest
python -I -B reference/check.py submission/mu020.json
python -I -B reference/check.py submission/mu022.json
python -I -B diagnostics.py --zig zig
python -I -B study/check_mix.py
```

For GCC, replace the last command above with `python -I -B diagnostics.py --cxx g++`. An alternative driver such as `--cxx clang++` may be used with the same floating-point requirements. Default invocation still uses Zig. The [Linux GCC 11.4.0 diagnostics](records/diagnostics-linux.log) and [Windows Zig diagnostics](records/diagnostics.log) both pass. These are diagnostic checks of the formulas and failure controls. The registered witnesses and the programs used to certify the continuum bounds are unchanged.

An optional symbolic check, `python -I -B study/check_algebra.py`, needs SymPy. The recorded diagnostics check 40,960 signed deviatoric components, 5,038 test boxes and 9,783 atom evaluations, rejection of a changed lower input, and two intentionally impossible upper bounds. Independent samples are a way to detect mistakes. They do not replace the proof.

## Context and attribution

The checker, elastic stress formulas, residual parameterization and initial records come from Walter Lehn's [problem and companion](https://github.com/OpenRSI-Foundation/physics-commons/issues/609). [李文韬's #735](https://github.com/OpenRSI-Foundation/physics-commons/issues/735) reports checker scores 4.303908 and 4.167844 and upper bounds 4.361 and 4.219. Its cap test is related prior work. Compared with those reported values, the new checker scores increase by 0.000800 and 0.000705, and the upper bounds decrease by 0.04370 and 0.03830. We also certify the continuum lower side. The comparison uses the figures in #735 as submitted. For historical context see [Ponter et al. on linear matching in rolling and sliding contact](https://www.sciencedirect.com/science/article/pii/S0020768305003070).

OpenAI Codex (GPT-6) assisted with the research, programming, checks and writing. Original text and data are offered under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) and original code under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Upstream material retains its [original license and credit](https://github.com/xallace/physics-commons-h3d-shakedown/blob/d36b78ed5fb80f49972d19d1587e6fc4062cd519/LICENSE).
