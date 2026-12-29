# PC-91299 · Global stability of long Coulomb chains at softening

**Partial result.** For every integer $N\ge30000$, the straight chain is the unique ground state up to permutation at $\beta=b_N$. Thus no competing state has lower energy before the first linear instability. The proof permits full axial relaxation and ties in the axial projections. The transverse displacement may take values in any finite-dimensional Euclidean space. The [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091299/) starts at $N=6$. This snapshot makes no claim below 30000.

## Reading the proof

1. [Energy](energy.md) gives the scaled pressure identity, loss estimates and Fourier residual. [Geometry](geometry.md) proves the estimates on the axial equilibrium.
2. The [six-site inequality](unified9_window.md) is the finite certificate at uniform spacing. [Transport](transport.md) moves this inequality to the reference spacings. [Stress](stress.md) is the separate small-amplitude estimate.
3. The [main argument](proof.md) combines these results for every $N\ge38000$. It includes the large-size argument, without an appeal to previous cutoffs.
4. The [weighted extension](advance18.md) replaces the estimates specified there for $30000\le N\le38000$. Use it together with the main argument. In particular, replace the trial parameters, short-gap bounds, transport tolerance, active counts and final stress constants together. The Fourier norm and six-site certificate are shared.

Each local statement uses its own equation numbers. The pressure identity uses actual axial order, while the spacings are those of the reference equilibrium. A missing edge has zero pressure in a truncated window. Extension by zero applies to transverse vectors.

## Verification

Use standard Python 3.12 in this directory. Run the command without optimization flags.

~~~text
python -I -B replay.py
~~~

The program runs nine standalone checks in isolated interpreters and compares their output with [the reference transcript](check_output.txt). All comparisons used by the proof are integer or rational. The scripts also check some older weaker parameter choices. The following map identifies the parts used in this version.

| File | What to check |
|---|---|
| [unified9_check.py](unified9_check.py) | Rebuild the breadth-first subdivision of the five-dimensional axial cube from [the tree](unified9_cover.gz). Verify every branch, support and matrix tangent at every vertex, and identify the local boxes. |
| [unified9_aux.py](unified9_aux.py) | Local boxes, coefficient sums, projections, uniform pressure, scalar estimates and Fourier lower polynomial. |
| [unified12_check.py](unified12_check.py) | Two stronger supporting envelopes for the same tree in the window proof §4. |
| [uniform13_check.py](uniform13_check.py) | Tail, Gram bound 57, rescaled scalar stress constants and power sums. |
| [uniform14_check.py](uniform14_check.py) | Two-variable Bernstein tests for the clipped transport derivative. |
| [uniform15_check.py](uniform15_check.py) | Improved nearest stress coefficient .214 at peak at most .03. |
| [uniform16_check.py](uniform16_check.py) | Main trial, 14 short-gap radii, transfer, outward Fourier quadrature, peaks and stress comparison. |
| [large_check.py](large_check.py) | Harmonic and cut bounds, larger-size transitions and width inequalities. |
| [advance18_check.py](advance18_check.py) | Replacement constants for the added interval, including 16 tent bounds, weighted charges, peaks and stress. |

The optional [search script](unified9_build.py) uses NumPy and may replace the tree. Run it only in a separate copy to explore alternative proposals. The verifier uses the supplied tree directly. The analytic reductions, estimates that hold for every length and equality analysis require the written proofs. These scripts are author checks. The project lists expert verification.

## Provenance

[Problem excerpt from the official catalogue](problem.json) · [Research record](log.md) · [Selected redacted events](trace/session.jsonl) · [Coverage and exclusions](trace/manifest.json).

The original formulation and scalar estimate are due to [Xinglang Zhang and Zhiqing Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/11850). See their [proof](https://github.com/DelicateNorman/ion-chain-escape/blob/9adea2ea7440351cfd4631133430c65842bb3ed8/proof.md). Related results include [the small-amplitude barrier](https://github.com/OpenRSI-Foundation/physics-commons/issues/13049) and [a uniform ratio improvement](https://github.com/OpenRSI-Foundation/physics-commons/issues/13678). This submission concerns the exact threshold with unrestricted amplitude for all sufficiently large sizes.

Zongzheng Zhang, Tsinghua University. Research and checks assisted by OpenAI Codex with GPT-6. Original text and data CC BY 4.0, code Apache-2.0. Cited work remains credited to its authors.
