# One-port readout for twin superradiant pulses

Zongzheng Zhang · Tsinghua University · [Physics Commons PC-5966](https://openrsi.foundation/openrsi-physics/commons/p/PC-005966/)

[Paper](submission/PC-5966.pdf) · [TeX source](src/main.tex) · [Review and development log](log.md) · [Verification summary](check_output.txt)

A balanced spatial splitter and threshold detectors on just one port support a bounded estimator of ideal parity after photon loss, collisions and independent dark counts. The Fisher information of the entire click-count likelihood is quadratic in N on a stated operating interval under the resource and overlap assumptions of Theorem 1.

The finite-size inequality (4) holds for every even $N\ge2$, $M\ge N$, $0<\eta\le1$ and $0\le d<1$ in the stated model. **Uniform quadratic scaling** uses $\tau\ge\tau_0>0$, $M\ge N^2$, $N(1-\eta)\le L$ and $Md\le D_0$ for fixed finite budgets, with $N\ge2L$ and $M\ge2D_0$. These last two conditions hold eventually. For all-size constants one can instead impose uniform positive lower bounds on $\eta$ and $1-d$. Section 8 bounds the information from above when a two-photon signal is lost or the array fills with dark counts.

The main theorem assumes balanced, mode-independent mixing and uniform photon loss per incident pair. The detector total-variation budget applies to classical count errors. Section 8 gives a separate sufficient operator bound for optical errors. A common scalar efficiency cannot certify general arm or port asymmetry. Preparation yield and earlier source collection are outside the per-incident-pair budget. To count per emitted pair, include independent uniform collection losses in the common transmission. Emitter inhomogeneity and dephasing require an independently verified overlap floor for fixed photon numbers.

The pulse analysis supplies a uniform one-body purity bound and explicit delay and detuning tolerances for the ideal Dicke cascade. The examples evaluate a finite array as well as a scaling family. At N = 16 the matched Dicke example with 256 bins, transmission 63/64 and dark probability 1/5120 gives classical Fisher information 32.6140 against ideal quantum information 123.3544.

The precision is local and per incident pulse pair. It requires a phase lock, mode control and end-to-end performance that improves with N. A fixed array with 75% transmission has markedly smaller information at N = 16. The hardware numbers describe design requirements and a component comparison. No experiment or unlimited scaling of current devices is claimed.

## Reproduction

Use Python 3.12 from this checkout with no additional packages. This verifies the SHA-256 manifest and reruns all Python checks against the archived output.

```sh
python -I -B reproduce.py
```

[readout.py](checks/readout.py) tests exact conditional parity with a direct Stirling-number count and computes complete likelihoods for seven even N values and three overlaps. [dicke.py](checks/dicke.py) evaluates exact rational exchange integrals for the multimode pulse and differentiates the ideal number law before applying the same detector. The likelihoods use 72-digit decimal arithmetic. See [single-mode tests](records/readout.txt) and [Dicke tests](records/dicke.txt).

[small_size.py](checks/small_size.py) verifies a further 15 two-photon cases exactly, including survival approaching zero and dark probability approaching one. See the [recorded information ratios and upper bounds](records/small_size.txt).

## Lean supplement

Fifteen Lean theorems cover the occupancy support, normalization and weight recursion, a bound on the weights, full and centered likelihood inequalities, finite spectral slope and information estimates. The optical model, dark inversion, pulse overlap, error budgets and numerical examples rely on the paper and computation.

Use Lean 4.35.0 from a matching Mathlib build. Replace the path below with the absolute path of this checkout.

```sh
lake env lean -DwarningAsError=true /path/to/repo/formal/Readout.lean
lake env lean -DwarningAsError=true /path/to/repo/formal/Fisher.lean
```

The [independent compiler output](records/independent-lean.txt) includes file hashes and the axiom report for each theorem. The problem has expert review. No end-to-end automated verification is claimed. The article can be built with `tectonic src/main.tex`. The manifest identifies the archived PDF build.

## Credit and licensing

Citations and prior work are in the paper. OpenAI GPT-6 in Codex assisted with research, drafting, computation and review. The log records technical milestones and checks. A complete session export is not included.

Original prose and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) and original code under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Linked works keep their own terms.
