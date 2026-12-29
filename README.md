# PC-91296 · Repeated strokes at the fixed target

Zongzheng Zhang · Tsinghua University

**Partial result.** For the [official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091296/) we prove, at $|x(T)|=0.01$, that any common minimizer must be analytic and execute a **pure translation by exactly 0.005 in magnitude in each half**. The lifted turn is zero. At every return of the initial heading, the lateral position must also be zero. There are finitely many such returns, each a simple crossing or a quadratic contact. For a stroke with quarter-shift sign reversal even each quarter must translate purely horizontally.

The [original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/11659) and its [pinned analysis, §§2,10](https://github.com/DelicateNorman/odd-swimmer-locking/blob/866f232b5812b29cb4871fe5a170659f90ea574c/proof.md) supply attainment, the cost ceiling of 0.02763 and a conditional endpoint test. We remove its two hypotheses using a cost variation and curvature, independently of any harmonic cutoff or small-target expansion. The full comparison remains open because the necessary conditions may still admit a common minimizer.

1. [Amplitude and cost derivative](proof.md) · [check](verify.py) · [output](check_output.txt).
2. [Endpoint obstruction](endpoint.md) · [check](endpoint_check.py) · [output](endpoint_results.txt).
3. [Heading, differential independence and phase](phase.md) · [check](angle_check.py) · [output](angle_results.txt).
4. [Research record](log.md).

Use Python 3.7+ with its standard library.

~~~sh
python -I -B verify.py
python -I -B endpoint_check.py
python -I -B angle_check.py
~~~

The scripts prove finite polynomial signs and scalar inequalities by exact arithmetic. The path-space implications are analytic. No external review or formal verification is claimed.
