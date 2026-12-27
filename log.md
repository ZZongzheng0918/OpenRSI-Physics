# PC-90962 research log

Zongzheng Zhang, Tsinghua University · 26–27 December 2026, UTC

This log consolidates the earlier partial submission, later local calculations and the submission audit. The [trace](trace/session.jsonl) is a timestamped selection of actual scientific tool calls and results from the main session. It includes earlier public excerpts, draft code and unsuccessful computations. It ends at the proof-candidate stage. It excludes other tasks, private discussion, internal reasoning, identifiers, separate AI worker sessions and the later editorial review recorded below. Some output is shortened or omitted. Calls referencing transient variables document the search and are not intended as a runnable program. Use [replay.py](replay.py) for reproduction. The [manifest](trace/manifest.json) marks the trace incomplete.

## 26 December

* Began with the disk mode Hessian and the distance representation. A phase test at order 22 failed. The disk and perimeter estimates were developed separately from the general intermediate-frequency problem.
* Obtained a preliminary high-perimeter exclusion from three families of spectral inequalities using heat content. Used conformal transplantation for lower frequencies, then a real trial for the imaginary part. The reciprocal derivative avoids unbounded products of the derivative of the map in the gradient trial.
* The early numerical comparisons were insufficient for general shapes. Keeping the angular interactions and using triangular coefficient budgets led to explicit low-frequency results. The original [partial result](https://github.com/OpenRSI-Foundation/physics-commons/issues/9471) included the comparison through 14. Subsequent experiments on missing coefficients and resonant pairs did not cover arbitrary mixtures.

## 27 December · extensions

* At 03–05 UTC the perimeter estimates were sharpened, the signed corrections extended and log-radius coordinates used for a cubic expansion and a bounded residual. A trial phase enclosure at $k=4.69$ failed. The phase was instead represented through the arctangent with positive real denominator. The joint estimate through 67.5 had maximum normalized cost 0.999802. The low and high global comparisons still left $26<\omega<1100$.
* Straight sides were initially studied by local shape variations. This did not rule out every configuration. For the final proof the conformal and logarithmic representations admit these shapes directly.
* At 08–09 UTC used real spectral shifts, directional heat bounds and an upper bound on the phase spread. A weighted mode test on the slope of a log-radius graph handled the near-disk cases up to the outer perimeter threshold for $16\le k\le22$.
* The initial trial failed on the band $5.099\le k\le5.139$ in the negative direction, including a negative pair margin for output 7. Restored the endpoint sine term in the infinite diagonal, shortened the cells and varied the trial with frequency. Used a weighted Cauchy inequality for the Taylor coefficients of the square root of the derivative. The final procedure retains the sign of the cubic adjustment before bounding its absolute value. Converted exploratory numerical contractions to scaled integer matrix products and ball enclosures. Explicit upper endpoints were used for the maxima.
* The final contact computation passed all 430 directional tests on 215 closed cells. The smallest certified gap in the integer record is 122856 at $k\in[15.713,15.838]$, negative direction. This gap is an auxiliary quantity. It does not give a shape-independent deficit in flow.

## Submission audit

The scientific tests were rerun from a clean extraction. Separate AI checks examined the spectral and phase estimates, the high-frequency graph argument, and the contact proof. These are internal checks. The audit identified two corrections to the draft proofs.

* In the separated Fourier term of the cubic proof the exact multiplier in front of the integral is the imaginary unit. The draft used twice that value. The corrected estimate is stronger and gives a direct proof of the allowance (R2). Both numerical tests retain their original conservative allowances.
* In the quartic integration table there are up to 166 rounded contributions before aggregation. The corrected error tally still fits the original budget. The signed radial moment is estimated as two unit-mass moments.

Added a single proof with the dependency order, an arithmetic map, a rational scalar audit and a second reserve implementation. The latter shares the analytic enclosures but recomputes each successful recurrence with exact integer gap numerators. Commands from the submission directory were

~~~sh
python -I -B replay.py
python -I -B coverage4.py
python -I -B kernel_audit4.py
python -I -B scalars.py
python -I -B reserves.py
~~~

The first reproduced 27 outputs. The additional checks verified coverage and profile transfers, all 2,029,019 integral matrix entries, the mass and frequency bounds and all 16,016 reserve tests. See [check_output.txt](check_output.txt) and the individual records in [submission](submission/). The release includes the corrected written arguments. The 27 original verification programs, input tables and their records were unchanged.
