# Pure-translation certificate record

**Historical record.** The initial harmonic projection used here was corrected during the [proof audit](AUDIT.md). The present scripts and linked results include the correction. The final defect upper bound is 0.073.

Local work on 2026-12-29 UTC. All recorded estimates use the original finite target.

- 03:58–04:01. Used the half-period necessary conditions to treat a pure translation as the candidate. The frozen quadratic effort suggests the two velocity residuals in [pure.md](pure.md). Numerical searches varied a periodic potential and a residual weight against pointwise quadratic forms.
- 04:02–04:05. Replaced the potential by polynomials in the two half-angle tangents and trigonometric functions of heading. A polynomial sign test certified inequalities for the competing signs of horizontal translation.
- 04:06–04:08. An initial area ansatz failed near zero shape at nonzero heading. Moving the area correction to the heading-independent part of the potential gave separate upper and lower area bounds. Direct differentiation of the calibrated residual and Fourier inversion gave bounds on the first frequency and the entire tail. The opposite-time tail check was tightened by increasing its exact summation range to 400.
- 04:09–04:11. A consistency review flagged a transposed product in the Young-inequality correction. The correction now uses row products of the linear coefficient matrix, as required by the Euclidean norm of its transpose applied to velocity. The complete [mode and polynomial checks](pure_results.txt) were rerun after correction. The cost threshold 0.026935 comes from the separate [trial certificate](trial.md).
- 04:12–04:14. Eliminated the two accelerations in the Euler–Lagrange equation and isolated the leading cancellation in the derivative of the second residual. Convexity in the local scalar coefficient made it possible to check both endpoints with a common coefficient for the two linear velocity terms. This stage aimed at 0.083. The initial version omitted a mixed term in the signed area. See the [updated interval replay](pure_el_results.txt) and [heading-return lower bound](returns.md) for the corrected contradiction.

Replay with Python 3.7 or newer in this directory.

```
python -I -B pure_modes.py
python -I -B pure_check.py
python -I -B pure_el.py
```

The outputs use decimals for readability. Comparisons use rational arithmetic or integer intervals with directed rounding. The numerical exploration is optional and plays no role in the sign certificates.
