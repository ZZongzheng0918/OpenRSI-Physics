# Two verified finite-target trials for PC-91296

For the [specified swimmer](https://github.com/OpenRSI-Foundation/physics-commons/issues/11659) with $T=\pi/2$, these are rigorous **upper bounds** at $x(T)=-1/100$,

$$
 J_{\rm repeat}<0.026934312149219619,\qquad
 J_{\rm all}<0.026934312131422848 .
$$

The gap of about $1.78\times10^{-11}$ between the two trial costs does not prove a gap between the minima. A lower bound for all repeated strokes is still needed for that argument. Both trials have a small nonzero final angle around $-5.21\times10^{-6}$ radians. They therefore satisfy the free-angle specification.

## Candidate paths

Use the [shape coordinates](proof.md) $z=(s,d)$, $\alpha_-=s+d$, $\alpha_+=s-d$. Each row $(j,p,q,r,u)$ of [trial_coeffs.json](trial_coeffs.json) adds

$$
 10^{-16}\lambda\big(p\cos(4jt)+q\sin(4jt),\,
                      r\cos(4jt)+u\sin(4jt)\big)
$$

to the shape. Both paths are smooth on the circle. Every frequency index of the first path is even, giving the required half-period. The two values bounding the scale are $1-m/10^{20}$ with $m=765963,765960$ for repeat and $m=1420570,1420567$ for free, in increasing order of scale.

The [proposal](https://github.com/DelicateNorman/odd-swimmer-locking/blob/866f232b5812b29cb4871fe5a170659f90ea574c/trial.json) supplies the approximate starting ellipse for the [optional numerical search](trial_search.py). The search increases the Fourier cutoff, enforcing the projected displacement numerically and keeping the secular angle drift. The floating-point optimizer and its stopping criteria have no role in verification.

## Interval proof

[trial_check.py](trial_check.py) evaluates the body rates $(X,Y,W)$ by the adjugate of the rigid block of the integrated resistance in [the derivation](proof.md). In detail, set $a=s+d,b=s-d$, $f=1+\cos(a)/2,\ g=1+\cos(b)/2$. The two rank-one rows evaluated on the rates are

$$
 P=\sin(a)X+\cos(a)Y-fW+\dot a,\qquad
 Q=-\sin(b)X+\cos(b)Y+gW+\dot b.
$$

The half-sum and half-difference joint loads are $b_s=(P+Q)/2-\dot s/3$ and $b_d=(P-Q)/2+(W-\dot d)/3$. Thus the command components in these coordinates are $s+(25b_s+15b_d)/34$ and $d+(-15b_s+25b_d)/34$. The running cost is the sum of their squares. From zero pose integrate $\dot x=X\cos\theta-Y\sin\theta$, $\dot y=X\sin\theta+Y\cos\theta$, $\dot\theta=W$. There is no phase or endpoint correction.

For each cell $[t_i,t_i+h]$ of the 160 equal time cells, the program uses series of length 21 in a formal increment. They enclose normalized derivatives through order 20 by the chain rule. It makes two evaluations. The first uses the left endpoint. The second uses a constant term enclosing the whole time cell. The determinant is checked strictly positive at each evaluation. The heading series takes its positive-degree terms from integrating the series of $W$. Its constant coefficient in the second evaluation is the running left-heading interval plus $[0,h]$ times the cell-wide interval of $W$. Hence the second evaluation encloses the normalized time derivatives at every point of the cell. This argument also applies uniformly to a scale interval.

For each scalar integrand, denote the two coefficient arrays by $a_j,b_j$. The integral over that cell lies in

$$
 \sum_{j=0}^{19}a_j\frac{h^{j+1}}{j+1}+b_{20}\frac{h^{21}}{21}.
$$

This follows by integrating the Taylor formula with the twentieth derivative enclosed over the entire cell. The left-heading enclosure propagates by induction. At the two scale endpoints, the signed final abscissas strictly bracket $-1/100$ for each trial. The positive resistance block and continuous shape dependence imply continuity in scale. Thus each bracket contains a feasible scale. The scale-interval evaluation proves the following cost enclosures for the **feasible trials**, with denominator $10^{18}$.

| Trial | Lower numerator | Upper numerator |
|---|---:|---:|
| Repeated | 26934312149219616 | 26934312149219619 |
| Free | 26934312131422845 | 26934312131422848 |

## Replay and additional research log

Run with Python and python-flint. The [recorded verification](trial_results.txt) used Python 3.12.14, python-flint 0.9.0, 160-bit Arb arithmetic. No numerical search is required.

~~~sh
python -I -B trial_check.py
~~~

29 December 2026, roughly 04:05–04:09 UTC. Inspected the original feasible path and resistance formulas. Optimized a repeated series with eleven positive modes, then enabled all indices through 22. Converted the coefficients to fixed integers. Located two narrow scale intervals and checked both endpoints, the full scale boxes and the cost using the integral remainder above. The optional search uses NumPy and SciPy. Slightly different output coefficients across optimizers are expected.
