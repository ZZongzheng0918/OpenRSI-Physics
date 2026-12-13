# Research log · PC-90033

2026-12-13. Investigation of the plate-ball cut time for expert review.

- Rechecked the project list and current GitHub issues. Several initially attractive problems already have relevant solutions, including PC-90006, PC-90009 and PC-90012. PC-90032 has a recent claim. Selected the [plate-ball question #691](https://github.com/OpenRSI-Foundation/physics-commons/issues/691), [accepted as PC-90033](https://github.com/OpenRSI-Foundation/physics-commons/issues/691#issuecomment-7669467370). A keyword and problem-number search found no same-problem solution at the time of checking. This is not a priority guarantee.
- The proposed problem accepts a proved computation rule. A search for a few symmetry crossings cannot certify global optimality. The plan is to prove that the whole family of possibly faster minimizing paths can be searched on a compact set for each strictly pre-cut endpoint, and use a separate strict post-cut test.
- For an arbitrary fixed endpoint, the unbounded parameters in normal shooting present a difficulty. I first considered bounding the minimum eigenvalue of an endpoint Gram matrix by a search over all controls. A direct estimate on the normal multiplier gives a simpler effective bound instead. The bound uses the mismatch between the actual orientation and ordinary straight rolling to the same planar displacement.
- A period-based slow steering construction gives a way to prescribe an orientation at vanishing excess length over a long straight translation. This also rules out an infinite cut time for a nonstraight trajectory that becomes asymptotically straight.
- The original problem fixes both terminal position and full orientation. All tests use these constraints.

## Derivation and checks

- Replaced an initial three-block approximation plus an unspecified small correction by eight explicit blocks. The final five supply a local map of three parameters close enough to the identity for Brouwer's fixed point theorem. This yields the exact-pose bound (4a) with an explicit threshold.
- Proved the bound on all normal multipliers by comparing the angular primitive with its projection to one axis. Derived nonsingularity strictly before the cut from the second variation and a regular tail. A separate search using step functions with a five-parameter correction covers all strictly shorter competitors, including those admitting a singular representative.
- The exact-real input convention matters. Six Fourier directions for r = 25 force a negative feasible direction for certain nonzero initial angles arbitrarily close to equilibrium, giving discontinuity there. A test based on floating-point equality of angles would be unreliable.
- Found an exact curved example with two equal-length semicircles. The orientation lower bound uses the two possible terminal quaternion signs.
- `python -I checks.py` verified the supporting scalar estimates, including 25/128 < 1/4, and a 24-place interval for the semicircle cut time. See `checks.txt`.
- `python -I experiment.py` independently integrated the original rolling dynamics by RK4. The maximum Frobenius error of the two semicircle orientations versus the target dropped from 1.307e-8 (256 steps) to 2.034e-13 (4096 steps). The eight-block test used N=4096 and one-period matrix powers. In a sample correction experiment the rotation error fell from 3.386e-4 to 4.974e-10. See `experiment.txt`. These floating-point diagnostics are separate from the proof.
- This first stage only verified scalar estimates and diagnostic experiments. The next stage added the general algorithm.

## Implementation and proof audit · 2026-12-13

- Rechecked the sign in the spatial differential, the constant-speed multiplier equations and the order of rotations against the stated world-to-body convention. Verified the role of a regular tail in the second variation, including the mixed term with one prefix variation. The closure argument covers the cut itself.
- Normalized the horizon to one and removed the planar offset by conjugation. Developed a quaternion comparison using an auxiliary normal trajectory on each lift. When the inequalities hold they give a global lower bound independent of box traversal. Used measured residuals with a strict contraction and cost slack for the upper bound. See [the derivations](solver-notes.md).
- Implemented a Taylor enclosure with derivative bounds in Arb. Discovered that a computed enclosure of a sum of squares at zero could include tiny negative values and cause an indeterminate square root. Restricted the enclosure to the known nonnegative range and added tests for zero residual and singular samples. Earlier inconclusive outputs are retained in [the solver trace](trace/solver-tools.json).
- Numerical proposals for some parameters failed one of the lift tests. For example, the initial trial at r = 0.05, theta0 = 0, c0 = 0.60 did not certify the same-lift condition. Inconclusive results are not used as bounds. The exact semicircle family has its own proof.
- Audited the exhaustive schedule. Originally the same mesh handled both the polygon and the correction. A fixed set of well-conditioned sample times is needed for the stated density argument. Allowed refinement of the control mesh through multiples of the fixed sample count, included this count in the enumeration and added a regression test that also rejects a nondivisor.
- Checked local injectivity with an interval Jacobian, speed and momentum exclusions, both lifts, position exclusions and the handling of insufficient budgets. General global coverage is expensive. No complete nontrivial traversal of the large five-dimensional initial box is reported.
- Built a second verifier for two noncircular certificates using Python integers, different curvature propagation, a separate step size, cosine comparisons and eight correction nodes. It passed both pairs. The Arb checker for these pairs uses twelve correction nodes. Both programs rely on the mathematical bounds in the appendix.
- Replayed all eight saved certificates, ten tests (including tampering and rejection), the scalar checks and the independent RK4 diagnostic. See [the complete local output](replay-output.txt). The solver is not an official checker or a formalization of the proof.

## Witness generation

Run from the project root with the pinned packages installed. The numerical proposals can depend on the platform. The archived rational witnesses are the inputs for deterministic certification.

```sh
python -I -B solver/search.py --r 25 --theta0 "pi*2" --out certificates/straight.json
python -I -B solver/search.py --r 25 --theta0 0.000001 --tol 6.1 --no-scout --out certificates/near.json
python -I -B solver/search.py --c0 1/sqrt3 --tol 1e-30 --out certificates/semicircle.json
python -I -B solver/search.py --c0 0.75 --no-scout --tol 22 --trials 1 --out certificates/loop.json
python -I -B solver/search.py --c0 -0.55 --tol 1e-6 --out certificates/circle.json
python -I -B solver/search.py --r 0.001 --theta0 0.4 --c0 0.55 --tol 1e-6 --out certificates/pendulum2.json
python -I -B solver/search.py --r 0.008 --theta0 0.1 --alpha 0.3 --c0 0.55 --tol 1e-12 --out certificates/pendulum.json
python -I -B solver/search.py --r 0.008 --theta0 0.1 --alpha 0.3 --c0 0.55 --tol 1e-15 --out certificates/tight.json
python -I -B replay.py
```

Tools used were OpenAI Codex (GPT-6), CPython, python-flint, NumPy and SciPy. The material is submitted for expert evaluation of the full analytical argument. No claim of third-party validation or efficient worst-case runtime is made.
