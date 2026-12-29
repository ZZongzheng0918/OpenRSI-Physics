# Localized shape bound for a common minimizer

Assume equality of the optima at the [fixed target](https://github.com/OpenRSI-Foundation/physics-commons/issues/11659) and choose a common minimizer. In the notation of [pure.md](pure.md),

$$
 \boxed{\rho<0.01383,\qquad S>0.06940.}
$$

We use only the weaker consequence $J<0.026934313$ of [the verified trials](trial.md). All other inputs are inequalities in [pure.md](pure.md) and [phase.md](phase.md).

## 1. A tighter calibration

Take the second row of the necessary bounds in [pure.md](pure.md). The fundamental term of $s\pm d$ has amplitude $S\sqrt{1+k^2}<2.50\cdot0.0795$. Including the means, the two component error bounds are $\sqrt{1.91}\rho$ and $\sqrt{11.35}\rho$. Their sum plus the fundamental amplitude is below 0.28 at $\rho=0.01703$. Therefore $p=\tan((s+d)/2)$ and $q=\tan((s-d)/2)$ have absolute values below 0.15. The inequalities $|s|<0.104$ and $|d|<0.240$ give

$$
 |p+q|<0.11,\qquad |p-q|<0.25 .
$$

Indeed $|p+q|=|\tan s|(1-pq)<0.107(1+0.15^2)$. For opposite signs $|p-q|\le|\tan d|<0.2448$, while for equal signs $|p-q|\le0.15$. The tangent estimates follow by upper sine and lower cosine Taylor bounds.

On this smaller region, the calibration in [pure.md](pure.md) admits

$$
 J_h+2.663x_h\ \ge\
 0.67 E+0.12\int_0^\tau(5.4\hat s^2+\hat d^2)^2\,dt .
 \tag{1}
$$

Here $\hat z=(\hat s,\hat d)$ uses the seventh-degree arctangent polynomial in that proof. Reuse its potential with $\lambda=2.663$, $c=0.67$, $m=0$. The following coefficients in ascending power of $U=p+q$ have common denominator **100000**.

| Term | Numerators |
|---|---|
| $P_4$ | 2457, 47367, 6038, 62416, 461 |
| $P_3$ | −386, −60916, 6431, −24924 |
| $P_2$ | 684, 1338, −5065 |

[trial_energy_cal.py](trial_energy_cal.py) checks the two velocity-block minors and the cleared scalar remainder exactly. As in [pure.md](pure.md), the velocity correction is $-\epsilon CC^\top$, with $\epsilon=1/80000$. The code stores the transpose of the physical skew stiffness in its local variable L and takes its transpose when forming $C$. The 12 coefficients above are a separate witness found by optimizing sampled calibration inequalities. The exact proof uses only these fixed rationals.

The sign check uses $(p,q)=(0.15r,\pm0.15rw)$, the interchanged assignment and both signs of the half-heading tangent. Simultaneous reversal of all three tangents preserves the polynomial. For each box, the smallest values of $r(1+w)$ and $r(1-w)$ occur at the lower $r$ and respectively the lower and upper $w$. For the positive sign these products times 0.15 are $|p+q|,|p-q|$ respectively. For the negative sign exchange them. A rectangle is excluded only when a lower bound exceeds the permitted maximum. All other rectangles are subdivided until every Bernstein coefficient is positive after division by $r^2$. At $r=0$ the undivided inequality follows by continuity. [The run record](trial_energy_cal.txt) shows the eight accepted-leaf counts.

## 2. Extracting the fourth moment

Write $\langle\cdot\rangle$ for the average on the half-period and let $Q(z)=5.4s^2+d^2$. From $|z-\hat z|\le\epsilon|\hat z|$,

$$
 \sqrt{Q(z)}\le(1+2.33\epsilon)\sqrt{Q(\hat z)},\qquad
 \langle Q(\hat z)^2\rangle\ge0.9998\langle Q(z)\rangle^2 .
$$

The last inequality uses Jensen. In the Fourier convention of [pure.md](pure.md), after rotating the origin of integration to make the fundamental projection real, the first coefficients are

$$
 s_1=S+\frac{ik w_1}{1+k^2},\qquad
 d_1=ikS+\frac{w_1}{1+k^2}.
$$

Here the coefficient $w_1$ is taken with the same time shift. This is a Fourier-coordinate choice inside averages and leaves the original pose constraint untouched. By Parseval $|w_1|\le\sqrt2\,\rho$. Dropping the nonnegative squares of the errors and all other Fourier contributions gives

$$
 \langle Q(z)\rangle\ge\frac{5.4|s_1|^2+|d_1|^2}{2}
 \ge H(S,\rho):=\frac{5.4+k^2}{2}S^2-
 \frac{4.4k}{1+k^2}\cdot1.415 S\rho .
$$

The cross term has the difference $5.4-1$ because the cross terms in the two unweighted squares cancel. On the range used below $H$ is positive, increasing in $S$ and decreasing in $\rho$. Since $x_h=-1/200$ and $E=\tau\rho^2$, a lower bound $S\ge S_0$ and upper bound $\rho\le r$ imply

$$
 \rho^2<
 \frac{(0.026934313/2-0.013315)\,4/(333/106)
       -0.12\cdot0.9998 H(S_0,r)^2}{0.67}.
 \tag{2}
$$

Start with $S_0=0.0685$ and $r=0.01703$. Three applications of (2) yield successive upper bounds $0.01430,0.01410,0.01405$. Now use the area bound from [pure.md](pure.md),

$$
 0.03629<-\Gamma\le\pi k S^2+11.2\tau \rho^2 .
$$

The last upper bound on $\rho$ implies $S>0.06935$. Another application of (2) gives $\rho<0.01385$. Repeating once yields the boxed result. [trial_energy_rho.py](trial_energy_rho.py) checks all inequalities with exact rational arithmetic, using $333/106<\pi<355/113$. [Results](trial_energy_rho.txt) report decimal values only for readability.

## Reproduction

Run from this directory with the standard library. The first check uses the polynomial and Bernstein routines in the existing project.

~~~sh
python -I -B trial_energy_cal.py
python -I -B trial_energy_rho.py
~~~

29 December 2026 UTC. A coarse calibration search gave a candidate that failed at intermediate headings. A denser search and explicit pruning by both tangent constraints led to the accepted rational witness. No sample value is used to infer positivity.
