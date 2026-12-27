# Improved thermal light cones at and below the critical decay exponent

Zongzheng Zhang · Tsinghua University · [Physics Commons PC-2714](https://openrsi.foundation/openrsi-physics/commons/p/PC-002714/) · **Partial result**

[Read Theorem 1 and its proof](submission/thermal-windows.pdf) · [Source](src/main.tex) · [Proof audit](AUDIT.md) · [Technical log](log.md) · [Checker output](check_output.txt)

## What changes relative to issue 935

Consider a finite interval of spins with on-site dimension at most $d$, one-site terms of norm at most $J$ and two-site terms of norm at most $J|i-j|^{-\alpha}$. Fix $2<\alpha<3$ and $0<\beta<\infty$. Let $\gamma$ be the normalized Gibbs state. For single-site contractions $A,B$ at distance $r\ge 2$, Theorem 1 gives

$$
\|\gamma^{1/4}[A(t),B]\gamma^{1/4}\|_2\le C r^{-\zeta}
\quad\text{when}\quad |t|\le c r/L(r).
$$

The table uses $D=\log(\mathrm e+r)$ and $X=1+\log D$. Changing to the earlier logarithm convention affects only fixed factors. A smaller divisor gives a wider asymptotic time window.

| Decay exponent | Earlier divisor in [#935](https://github.com/OpenRSI-Foundation/physics-commons/issues/935) | Theorem 1 |
| --- | --- | --- |
| $\alpha=5/2$ | $X$ | $X^\kappa$ for every fixed $\kappa>0$ |
| $\alpha=9/4$ | $D^{1/4}$ | $D^\theta$ for every fixed $\theta>5/29$ |
| $\alpha=7/3$ | $D^{1/6}$ | $D^\theta$ for every fixed $\theta>1/10$ |
| $2<\alpha<5/2$ | $D^{5/2-\alpha}$ | $D^\theta$ for every fixed $\theta>\theta_*$, with $\theta_*<5/2-\alpha$ |
| $5/2<\alpha<3$ | $1$ | $1$ (previous result) |

For the general subcritical formula set $u=\alpha-2$, $p=1+u$, $b_0=1/2-u$. Then

$$
q_G=\min\left(\frac{p}{2(1-u)},\frac{2+4u}{5(1-u)}\right),\qquad
\theta_*=\max\left(\frac{b_0-u^2}{p},\frac{b_0}{p+u q_G}\right).
$$

**Order of quantifiers.** First fix $d,J,\alpha,\beta$ and the desired admissible exponent. Then there exist positive $c,C,\zeta$ for all intervals, admissible couplings, probes, distances and times in the window. No uniformity as $\kappa\downarrow0$ or $\theta\downarrow\theta_*$ is asserted. A strictly linear window for arbitrary interactions at or below $5/2$ remains open.

## What to review

The sole submission claim is Theorem 1, stated on page 1 and completed on pages 41–42. Its analytic argument is given in Sections 2–15. The most sensitive parts are the delay induction, interpolation on repeated blocks and spatial summation. The [audit](AUDIT.md) explains the order of choices and tests possible failure modes.

This is a separate submission following the [maintainer's suggestion in #935](https://github.com/OpenRSI-Foundation/physics-commons/issues/935#issuecomment-8102947588). It develops [research note 64](https://github.com/ZZongzheng0918/pc-2714-thermal-light-cones/blob/6911732db5ee5d96f48d05341f1692bffc3759d1/research/v64/output/pdf/velocity-v64.pdf) with explicit parameter choices and a shorter scope. The previous [#851](https://github.com/OpenRSI-Foundation/physics-commons/issues/851) and #935 supply context and earlier bounds. The further conjectural endpoint program, the supplemental tree argument and research note 86 are outside this submission. This package makes no claim of external verification.

## Reproduce

Run **`python -I -B reproduce.py`** from the repository root with NumPy installed. Tested with Python 3.12.14 and NumPy 2.3.5. The driver checks the SHA-256 manifest, runs the new exact rational tests and compares five finite diagnostics to the archived v64 tables. The latter use absolute tolerance $10^{-7}$ and relative tolerance $10^{-6}$ for agreement with the CSVs, with separate assertions in the code. The tests use no network. Rebuild the typeset paper separately with `tectonic --outdir build src/main.tex` after creating an empty build directory. The generated file is `build/main.pdf`. Fonts and PDF metadata can vary by installation.

The official checker for the full Lean target returned `valid=false` because `submission/Solution.lean` is absent. The exact JSON is in [check_output.txt](check_output.txt). Authorized users can run `python /path/to/official/check.py submission` with the original task package. The gated package is excluded. Local diagnostics and auxiliary formal results on earlier notes do not certify this theorem.

## Attribution and reuse

The manuscript lists sources and acknowledges OpenAI Codex assistance. Text and data are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), code under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). External sources retain their own terms.
