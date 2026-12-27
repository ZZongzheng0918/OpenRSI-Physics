# When a cycle becomes hidden in a multiwell oscillator

Zongzheng Zhang · Tsinghua University · [Physics Commons PC-14985](https://openrsi.foundation/openrsi-physics/commons/p/PC-014985/)

[Paper](submission/PC-14985.pdf) · [TeX source](src/main.tex) · [Review and development log](log.md) · [Verification summary](check_output.txt)

**Scope.** This is a partial result for a specified class of planar flows with energy-dependent damping and a smooth positive multiplier. The class includes unstable equilibria. The [submitted version](https://github.com/ZZongzheng0918/pc-14985-hidden-attractors/tree/e81a785a9102771b6f4b4261200bdbe80d439b4a) is [listed as AI-checked](https://github.com/OpenRSI-Foundation/physics-commons/issues/10219). The revision narrows the label and explains the literature comparison.

On a connected family of regular mechanical energy ovals, a cycle attracting from both sides is hidden exactly if a further regular zero of the damping law separates it from every finite end of that family. The result covers multiple wells, unstable equilibria and arbitrary smooth positive state-dependent damping multipliers.

The paper also gives a criterion for an arbitrary specified compact neighborhood attractor and proves that existence can be decided by testing the cycles alone. In the quadratic double well the hidden window is 0 < μ < (a−1)² for a > 1. A quartic damping example has four open ranges. Neither computation samples trajectories.

The exact examples distinguish neighborhood attraction from attraction of a set of positive measure. The latter adds μ = 0 in the quadratic example. For general smooth inputs a finite test assumes the extrema, roots and signs have been supplied. No claim about all autonomous systems is made.

**Prior work.** [Leonov and Kuznetsov](https://doi.org/10.1142/S0218127413300024) relate nested limit cycles in Hilbert’s sixteenth problem to hidden oscillations. See also [their explicit comparison on p. 341, note 8](https://www.ee.cityu.edu.hk/~gchen/pdf/Leonov-Nick.pdf#page=8). [Schweitzer, Ebeling and Tilch, equations (3)–(4)](https://arxiv.org/abs/cond-mat/0103360) give the canonical energy-dependent dissipation law. [Villari and Zanolin, Proposition 1](https://doi.org/10.1007/s10884-021-09984-2) use prescribed energies to produce multiple cycles. Our criterion tests which cycles are hidden on each regular branch, including the effect of saddle energies and repeated roots.

## Reproduction

Use Python 3.12 from this checkout with no additional packages. This verifies the SHA-256 manifest and reruns all Python checks against the archived output.

```sh
python -I -B reproduce.py
```

[check_parameters.py](checks/check_parameters.py) uses Sturm variation counts and exact real-root comparisons for 718 quadratic and 130 quartic parameter choices, plus separate repeated-root and saddle-level checks. See [the output](records/check_parameters.txt) and [verification notes](records/verification.md).

## Lean supplement

Eight Lean theorems verify energy and equilibrium identities, signs, hiddenness from the proven basin inclusions, parameter comparisons and uniform convergence into target neighborhoods under compact-band hypotheses. The dynamical hypotheses, invariant annuli, general classification and return-map proof remain on paper.

Use Lean 4.35.0 from a matching Mathlib build. Replace the path below with the absolute path of this checkout.

```sh
lake env lean -DwarningAsError=true /path/to/repo/formal/Hidden.lean
lake env lean -DwarningAsError=true /path/to/repo/formal/CompactBand.lean
```

The [independent compiler output](records/independent-lean.txt) includes file hashes and the axiom report for each theorem. The problem has expert review. No end-to-end automated verification is claimed. The article can be built with `tectonic src/main.tex`. The manifest identifies the archived PDF build.

## Credit and licensing

Citations and prior work are in the paper. OpenAI GPT-6 in Codex assisted with research, drafting, computation and review. The log records technical milestones and checks. A complete session export is not included.

Original prose and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) and original code under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Linked works keep their own terms.
