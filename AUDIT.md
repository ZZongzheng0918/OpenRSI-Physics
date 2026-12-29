# How the computations enter the strict comparison

The [main proof](SOLUTION.md) addresses the fixed real-angle, free-initial-shape problem. No restriction on the number of harmonics or the speed profile is imposed on a minimizer. The finite Fourier series is only a feasible **competitor**. The conclusion is qualitative strictness. The two upper bounds in [trial.md](trial.md) cannot establish it by subtraction.

## A correction that affects the proof

The initial calculation used an orthogonal projection of the first harmonic. Write $k=8(.28583)$ and $w=d_1-ik s_1$. In that projection
$$
 s_1=c+\frac{ik w}{1+k^2},\qquad d_1=ikc+\frac{w}{1+k^2}.
$$
It diagonalizes Euclidean length. Its signed area is
$$
 \operatorname{Im}(\bar s_1 d_1)=
 k|c|^2-\frac{k|w|^2}{(1+k^2)^2}
 +\frac{1-k^2}{1+k^2}\operatorname{Im}(\bar c w).
$$
The old area estimate omitted the last term. For instance $c=1,w=i$ makes the omitted term nonzero. Passing the old finite sign checks did not justify the old implication.

The [revised argument](pure.md) takes $c_1=(s_1-i d_1/k)/2$. It diagonalizes signed area. The mixed Euclidean term is retained in [the energy estimate, §4](pure_el.md). The identity tests in [pure_modes.py](pure_modes.py) cover a three-value grid in each of four real variables. Each polynomial has degree at most two in each variable, so the comparisons establish identities. That script bounds every mode after 400 by an integral estimate. In particular the first component's squared-error factor is below $.86^2$, which is slightly smaller than $.74$.

## Order of the implications

1. [Model](model.md), [localization](proof.md) and [trial](trial.md). The model identities test the rod matrix, its Schur complement, both shape bases and the sign and factor of the curvature. The global storage inequality uses the full period for existence. The second inequality uses repetition to localize a hypothetical common minimizer. The Arb proof encloses a repeated stroke with the target abscissa by continuity, using the cost on the **entire** bracket. Hence $J<.026935$ for that minimizer and $J_h<.026935/2$ on its first half.
2. [Endpoint](endpoint.md) and [phase](phase.md). The sign calculations rule out a fixed curvature line and certify the rotated wedge. The argument for singular endpoints comes before the use of a multiplier. The analytic continuation, rephasing and order of contact arguments are analytic steps. Consequently the half-pose is horizontal with zero lifted turn, and each heading zero has $y=0$.
3. [Area and residual](pure.md). The four calibrated inequalities give $x_h=-.005$ and first $E<.000228$, then $.0685<S<.0795$. The retained quartic with weight 5 gives $\rho<.0166$, hence $|s|<.104,\ |d|<.240$ and the tangent box required by the next step. The [second calibration](trial_energy_rho.md) with weight 5.4 gives $\rho<.0135,\ E<.000144,\ S>.0694$. Both of its scripts are now required.
4. [Returns](returns.md). The corrected heading has oscillation below $.00325$. The 390 scalar intervals cover every circular separation from $.11$ to $.50$ of a half-period, inclusively. Every negative component after a possible reflection is shorter than $.11\tau$. Its nearer endpoint is within $.055\tau$ of the sine minimum if that minimum is in the component. Together with the first integral and the lateral connection this gives $\max |d-.28583\dot s|>.085$.
5. [Multiplier](ratio96.md). Only §§1–2 of the return estimate are needed. The two endpoint tests certify 128 leaves each. They use the physical horizontal displacement, its boundary term and the signs $DJ+\lambda Dx(T)=0$, $2.45<\lambda<3$. The radial derivatives of the full cost and abscissa are both twice their half-period derivatives at this stroke.
6. [Stationarity](pure_el.md). On a larger multiplier interval $[2.2,3.3]$, the integer-interval calculation uses 4,562 leaves and the updated kinetic bound $.0835$. The rational upper bound for the **square** of the same maximum is below $.005227<.073^2$. Reflection changes only the sign of the defect. Thus the upper and lower bounds contradict each other. No lower bound on the gap in costs is inferred.

## Comparing the coefficient tables with the actual sign tests

Run the two commands in [README.md](README.md). [reproduction.txt](reproduction.txt) contains the thirteen primary checks and a supplementary nonvanishing argument. [check_output.txt](check_output.txt) concerns just the first localization calculation. The supplementary argument and the unrestricted trial are unnecessary for strictness.

[bridge_check.py](bridge_check.py) reads the seven sets of potential coefficients from the three Markdown tables. It reconstructs the gradients from monomials, including the half-angle chain rule, and builds the expressions in the proofs. The comparison shares rational polynomial arithmetic and the model numerators with the sign tests. It is an additional consistency check, not a second independent implementation of the entire proof.

- Four global energy rows and one localized row give five cleared scalar expressions. Each has degree at most four in the half-heading tangent. The code uses five distinct values and compares all coefficients in $p,q$ at each value. These 25 identities determine the entire polynomials.
- For each radial sign the code uses the 16 remaining parameter vertices after reflection. The cleared scalar form is quadratic in the two velocities. Its values at $(0,0),(\pm1,0),(0,\pm1),(1,1)$ determine all six coefficients. This checks 192 polynomial identities, including the orientation of $J_0$, the symmetrized derivative term and $-\epsilon CC^T$.
- [The 217 comparisons](bridge_results.txt) test the transcription and algebra. Positivity, coverage and rounding are checked separately in the programs listed in the [replay guide](README.md). Analytic variation, compactness, the interpretation of the interval integration and the inference from these checks remain for expert review.

[Research history](log.md) · [Selected tool events](trace/session.jsonl) · [Scope of the redacted record](trace/manifest.json)
