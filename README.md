# PC-91296 · Repeating the half-stroke strictly increases minimum effort

Zongzheng Zhang · Tsinghua University

**Full Solution candidate for expert review.** For the [official fixed-target problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091296/), the [proof](SOLUTION.md) gives
$$
 0<J_{\rm all}<J_{\rm repeat}<0.026935 .
$$
A putative common minimizer would force $\max |d-.28583\dot s|>.085$ by its returns to the starting heading, and $\max |d-.28583\dot s|<.073$ by its Euler–Lagrange equation. These bounds concern the same half-period of the same stroke. They do not measure the energy gap. The proof allows arbitrary $H^1$ shapes and free timing in the problem's time parametrization.

[Proposers and scope](https://github.com/OpenRSI-Foundation/physics-commons/issues/11659) · [Zhang and Cui's original results](https://github.com/DelicateNorman/odd-swimmer-locking/blob/866f232b5812b29cb4871fe5a170659f90ea574c/proof.md) · [Concurrent partial result #13107](https://github.com/OpenRSI-Foundation/physics-commons/issues/13107) · [Main proof](SOLUTION.md) · [Research record](log.md) · [Redacted tool events](trace/session.jsonl) · [Coverage and omissions](trace/manifest.json)

## Reproduction

Use a fresh Python environment. The [recorded run](reproduction.txt) uses Python 3.12 and python-flint 0.9.0. Only the trial verification needs python-flint. The other twelve main checks and the supplementary speed check use the standard library.

~~~sh
python -m pip install python-flint==0.9.0
python -I -B reproduce.py
python -I -B bridge_check.py
~~~

[The runner](reproduce.py) executes the fourteen checks separately and stops if any fails. [The second command](bridge_check.py) reads the actual coefficient tables in the three proof files, then compares 217 polynomial identities against the verification code. See [its output](bridge_results.txt). No numerical optimization or network access is used in the checks.

| Mathematical step | Verified input or claim | Script |
|---|---|---|
| [Localization](proof.md) | Shape bounds and radial cost derivative | [verify.py](verify.py) |
| [Resistance, basis and curvature](model.md) | Polynomial identities for the physical model | [model_check.py](model_check.py) |
| [Half-pose](endpoint.md) | Sign excluding a fixed curvature line | [endpoint_check.py](endpoint_check.py) |
| [Rephasing](phase.md) | Heading, two rotated wedges, velocity minors | [angle_check.py](angle_check.py) |
| [Feasibility](trial.md) | Scale bracket and rigorous integrated cost for [integer coefficients](trial_coeffs.json) | [trial_check.py](trial_check.py) |
| [Integral inequalities](pure.md) | Four energy, sign and area inequalities | [pure_check.py](pure_check.py) |
| [Harmonics](pure.md) | Infinite-tail estimates and propagated bounds | [pure_modes.py](pure_modes.py) |
| [Localized quartic](trial_energy_rho.md) | Stronger polynomial estimate after entering the smaller box | [trial_energy_cal.py](trial_energy_cal.py) |
| [Residual bound](trial_energy_rho.md) | Weighted Cauchy–Schwarz, Jensen and the improved area bounds | [trial_energy_rho.py](trial_energy_rho.py) |
| [Return cluster](returns.md) | Rotated connection and 390 chord intervals | [return_check.py](return_check.py) |
| [Lateral tangent](returns.md) | Pointwise lower bound on the defect | [return_velocity.py](return_velocity.py) |
| [Multiplier](ratio96.md) | $2.45<\lambda<3$ with $DJ+\lambda Dx=0$ | [ratio96_check.py](ratio96_check.py) |
| [Stationarity](pure_el.md) | Interval bounds for all Euler–Lagrange coefficients and upper defect estimate | [pure_el.py](pure_el.py) |

The runner also executes the [independent speed check](trial_energy_check.py) for a [supplementary result](trial_energy.md) after the thirteen main checks. The strict cost comparison is complete without that final result. A [proof audit](AUDIT.md) describes the corrected harmonic decomposition and the proof dependencies. The optional search programs use NumPy and SciPy. All proof parameters are fixed in the verification programs.

OpenAI Codex assisted with research, programming and writing. This is a computer-assisted argument. The analytic implications are written for human verification. No formal proof or review outcome is claimed.
