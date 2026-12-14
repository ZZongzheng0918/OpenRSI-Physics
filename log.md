# Research and verification log

13 December 2026 · Zongzheng Zhang, Tsinghua University · PC-90024

The [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/609) defines a static optimization over weakly equilibrated stresses and two finite numerical tests. The original controls, checker and analytic formulas are from [Walter Lehn's fixed version](https://github.com/xallace/physics-commons-h3d-shakedown/tree/d36b78ed5fb80f49972d19d1587e6fc4062cd519). OpenAI Codex (GPT-6) assisted with the autonomous research. A [selected session export](trace/README.md) records tool calls, outputs and changes of direction. Previous experiments appear there under working paths. Only files in the final package are needed for the mathematical replay.

## 1. Lower side

1. Reproduced the upstream 243-mode records 4.282098 and 4.149060 with the original isolated CLI. Used a squared hinge penalty for excessive squared equivalent stress on a grid. For fixed modes and positions this is a convex problem in the amplitudes. The first damped Newton solves with targets 4.335 and 4.200 developed large missed peaks. Reducing targets gave 4.288440 and 4.139210. A local extension by 132 modes scored 4.290968 and 4.090287. A peak at transverse position about 1.276 was missed in training.
2. Added guard regions, peak exchange using Sobol samples and local searches, with the commands below. The 375-mode fields scored 4.302557 and 4.163639. Additional scans gave only 4.30073808 and 4.16044319. Exact enclosures later validated 4.3005 and 4.1604. These controls are preserved as `study/control020.json` and `study/control022.json`.
3. A first 495-mode search to 4.318 and 4.178 was unstable. Very large coefficients and peaks between grid points made it unsuitable. Added diagonal damping to stabilize the linear solves and shifted the new centers. The final extension has ten lateral offsets, four depth decay rates and three channels. Starting from the controls, target 4.305 and 4.169. The first unblended 0.20 field had a good checker score, 4.304793, but at approximately (1.63028, 1.65305, 0.14896) the reciprocal local stress was only 4.29728. The unblended 0.22 field had an unloaded peak at depth about 4.69. Further projection experiments also missed peaks.
4. Take 92% of each lifted field and 8% of its control, extending the latter by zero amplitudes. `study/check_mix.py` confirms all 990 stored amplitudes against the two search outputs and controls. The resulting decimal JSON files in `submission/` are the only primal witnesses. The frozen checker scored them 4.304708 and 4.168549 with zero reported traction residuals. Full [CLI output](check_output.txt) is included.
5. Built the overlapping Taylor tables for the five unscaled deviatoric components, compactified the elastic half-space and enclosed both signs of the load. Initial versions had a missing factor $M^2$ in the normal radial excess in the large-distance chart and a real upper integrator. A contradictory bound motivated direct comparisons with the complex elastic formula. Corrected **both** implementations and discarded all affected results. The exact identity is tested in `study/check_algebra.py`. The final lower verifier succeeded at 4.3044 and 4.1682. Trying 4.3045 and 4.1683 hit depth 62 with unresolved boxes. This failure does not exclude those loads.

Optional search commands, with one BLAS thread and the pinned reference checked out as in the [README](README.md), are below. Use a scratch copy since optimization can change candidate files. The search path can vary across math libraries.

```sh
python -I study/robust.py 020 4.303
python -I study/robust.py 022 4.164
python -I study/lift.py 020 4.305
python -I study/lift.py 022 4.169
python -I study/check_mix.py
```

## 2. From one shear test to a three-component dual certificate

1. [Submission #735](https://github.com/OpenRSI-Foundation/physics-commons/issues/735) uses a sliding cap and a variance argument to obtain 4.361 and 4.219. It reports numerical fields without claiming continuum lower bounds. We also explored a cap on the shear row, using segment-wise vector multipliers, explicit balancing at the unloaded state and interval Taylor integration. After the formula correction, 128 segments gave 4.35670 and 4.21645. At 384 segments the bounds became 4.356393 and 4.215932. These exploratory results would leave widths above 1%. The final proof does not use them.
2. Tried compactly supported primal spline fields on the whole transverse domain. Starting from zero and projecting the 495-mode field both had difficulty controlling remote stresses. One representative projected 0.20 run ended at a sampled reciprocal near 4.28. Primal splines were not used in the certificate.
3. Changed the question to how all three equilibrium equations could constrain the stress. Parameterized a virtual velocity by a rolling component and a transverse stream function. Their derivatives give the five-component annihilator in [Section 2](proof.md). The pressure term cancels. This makes a pointwise weighted square completion possible everywhere, with no need to define a residual trace on an internal surface.
4. For numerical discovery only, sample the residual independently at Gauss nodes, constrained by the discrete weak equations $A^T Wr=0$. Here $A$ evaluates the test derivatives, $W$ contains quadrature weights. Minimize the squared yield excess with small regularization. Eliminate the five-dimensional residual blocks in each Newton system and solve the sparse Schur complement for velocity coefficients. A 24-strip trial gave a promising discrete prediction. At 28 strips and three Gauss points per axis per knot cell, use the saved iterate at step 100. The raw discrete dual diagnostics at that iterate were not tight. The velocity itself is useful even without convergence. Freeze the normalized coefficients rounded to integers at scale $10^{12}$. The exact saved files are `spline/b020.json` and `spline/b022.json`.
5. Independently select new nonnegative multipliers and rolling positions locally for each box, using a small support calculation for an intersection of five-dimensional balls. A midpoint exploration suggested limits near 4.31375 and 4.17735. These are heuristics only. Exact rational polynomial expansion followed by the affine integral enclosures first certified 4.32580 and 4.18890. Increased the resolution and charged a conservative unloaded bound for every fallback. Both final integrals at 4.31730 and 4.18070 have strictly positive lower sums. The proof uses only these final integral certificates.

The exploratory velocity commands are

```sh
python -I spline/better.py 020 28 3 4.335
python -I spline/better.py 022 28 3 4.199
python -I spline/expand.py trial020.json trial020.txt w020_28.npz
python -I spline/expand.py trial022.json trial022.txt w022_28.npz
```

## 3. Final checks

The publication tree uses `submission/` for only the two inputs to the original checker. The work tree used `tight/` for those files and `submission/` for the earlier controls. These names were updated in the publication scripts. Zig 0.13.0 compiled the proof code with contraction and fast math disabled. We checked both optimized builds (O3 during research and O2 from a clean temporary directory). The totals agree. Both use the same enclosures and assumptions. Primary validation used CPython 3.12.14. Search and diagnostics also used NumPy 2.3.5, SciPy 1.18.1 and SymPy. The exploratory cap integration used python-flint 0.9.0.

```sh
python -I -B verify_all.py --zig zig --jobs 6 --opt 2 --records fresh
python -I -B diagnostics.py --zig zig --reference reference
```

[Replay](records/replay.log) · [Diagnostics](records/diagnostics.log) · [Symbolic checks](study/algebra.log) · [Reported scores](check_output.txt)

The lower cover has 17,723,187 leaves in total. The upper integrator has 9,613,477 leaves in total. The comparison to the original checker is diagnostic. The independent spline probe checks a distinct evaluation of the weak test derivatives. A changed primal input and the impossible upper claims 4.25 and 4.10 were rejected. Passing these checks is not an independent peer review.

## 14 December 2026 · Portable diagnostics

Added a C++17 driver option to diagnostics.py and repeated the positive and negative controls with Windows Zig 0.13.0 and Linux GCC 11.4.0. The second run used Python 3.10.12, NumPy 1.21.5 and SciPy 1.8.0. Both rejected a changed input and two impossible upper endpoints. The last few digits of the diagnostic residuals vary across compilers. [Linux log](records/diagnostics-linux.log). No change was made to the interval bounds, primal or dual witnesses or the full replay program.
