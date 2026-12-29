# A short cluster of heading returns forces a large residual

Work by contradiction with a common minimizer and use the [endpoint](endpoint.md), [phase](phase.md), [trial](trial.md) and [pure translation](pure.md) results. All times below are on a circle of circumference $\tau=\pi/4$. The first half is a pure horizontal translation, so the lateral coordinate $y$ and lifted heading $\theta$ are periodic. Every zero of $\theta$ is a zero of $y$. There are finitely many such times, including zero.

**Claim.** The return times fit in an arc shorter than $.11\tau$. There exists a time at which
$$
 \dot y=0,\quad |d|>.089,\quad |\theta|<.080,\quad |d-.28583\dot s|>.085 .
$$
We first prove the first three assertions at the same time. The final step uses the energy first integral.

## 1. A circular variable

Put $a=.28583,\ b=.05293,\ K=\sqrt{a/b},\ \omega=1/\sqrt{ab}$ so $2.323<K<2.324$ and $8<\omega<8.131$. Write $\zeta=s+i d/K$ and use normalized RMS norms unless an integral is written. The residual estimate of [pure.md](pure.md) gives
$$
 \|\dot\zeta+i\omega\zeta\|_2\le\omega\rho,\qquad
 \rho<.01703,\qquad E<.000228 .
$$
Indeed the two components are $-(d-a\dot s)/a$ and $\omega(s+b\dot d)$, with $1/a<\omega$. Expand $\zeta=\sum Z_n e^{-8int}$. Then
$$
 \sum_{n\ne1}(n-1)^2|Z_n|^2\le
 \left(\frac{\omega\rho}{16-\omega}\right)^2<.0176^2,\qquad
 -\Gamma=\pi K\sum_n n |Z_n|^2.
$$
The first estimate uses $|8n-\omega|\ge(16-\omega)|n-1|$. The area identity follows by integrating $\operatorname{Im}(\bar\zeta\dot\zeta)$ and using periodicity. For $n\ne1$ the ratio $n/(n-1)^2$ lies in $[-1/4,2]$. Thus $.03629<-\Gamma<.04490$ implies
$$
 .0659<|Z_1|<.079,\quad \|\zeta\|_2<.081,\quad
 \|\zeta\|_\infty<.079+\pi(.0176)/\sqrt3<.112 .
$$
For the last bound apply Cauchy–Schwarz with the preceding weights. In particular $\|\dot\zeta\|_2<8.131(.081+.01703)$. For an arc of length $u\tau$ with $.11\le u\le.5$, its length in the $\zeta$ plane satisfies
$$
 M=\int_{\rm arc}|\dot\zeta|
 \le8.131(.112\tau u+\sqrt{\tau u E}) <1.05u . \tag{1}
$$

## 2. A rotating frame with small angular drift

Put $p=\tan((s+d)/2)$, $q=\tan((s-d)/2)$ and
$\eta=2\arctan(7(p-q)/27)$. We have $|s\pm d|<.284$ by the circular bound, so $|p|,|q|<.15$. The angular derivatives obey
$$
 .515<\eta_d<.531,\qquad |\eta_s|<.006,\qquad
 .515|d|\le|\eta|\le.531|d| .
$$
Indeed write $r=14/27$, $h=r(p-q)/2$. Then $\eta_d=r(1+(p^2+q^2)/2)/(1+h^2)$ and $\eta_s=r(p^2-q^2)/(2(1+h^2))$. The estimates apply also on the convex box $|s\pm d|\le .284$. The sign of $\eta$ is that of $d$.

Let $\Phi=\theta-\eta$. With $\mathcal R$ denoting rotation, the following estimates hold for every velocity:
$$
 |\dot\Phi|\le1.14|\zeta|^2|\dot\zeta|,\qquad
 \binom{\dot x}{\dot y}=\mathcal R_\Phi\binom{W_x}{-\dot s/3+W_y},
 \quad |W_x|\le .75|\zeta||\dot\zeta|,\quad
 |W_y|\le .21|\zeta|^2|\dot\zeta| .
\tag{2}
$$
For direct verification [return_check.py](return_check.py) uses the body connection from [endpoint_check.py](endpoint_check.py) and applies $\mathcal R_\eta$ to its translation rows. Its common denominator is the positive connection denominator times $1+h^2$. The three residual rows are precisely the angular row less $d\eta$, the rotated first row, and the rotated second row plus $ds/3$. For each row $B$ it bounds $B_s^2+2.324^2 B_d^2$ by the square of the corresponding coefficient in (2), replacing $|\zeta|^2$ by the lower bound
$$
 .97^2[(p+q)^2+(p-q)^2/2.324^2]
$$
from the derivative of arctangent. After clearing denominators, set $(p,q)=(.15t,\pm.15tw)$ or interchange the coordinates. Simultaneous negation leaves each polynomial unchanged. Remove $t^2$ or $t^4$ after checking every exponent, and use positive Bernstein coefficients on $[0,1]^2$ as in the endpoint lemma. At zero the original weak inequalities follow by continuity.

By periodicity any difference in $\Phi$ is bounded by half its total variation. By Cauchy–Schwarz this gives
$$
 \operatorname{osc}\Phi\le .57\tau\|\zeta\|_\infty\|\zeta\|_2\|\dot\zeta\|_2<.00325.
$$
Since $\theta(0)=0$ and $|d|\le.240$, $|\Phi|\le.531(.240)+.00325<.131$ and $|\theta|<.26$. Integrating (2) along a shorter arc from zero also gives $|y|<.09$: pull out $\cos\Phi(0)$ in the $\dot s$ term and use $|s|<.104$, $M<.525$ by enlarging to a half-circle if needed. The bound is
$$
 2(.104)/3+.525[.00325/3+.131(.75)(.112)+.21(.112)^2]<.09 .
$$

## 3. Separation of two returns is impossible outside a short arc

Suppose the endpoints of the arc in (1) are both heading returns. They have equal $y$. From (2), on that arc $|\Phi-\Phi_{\rm start}|\le1.14(.112)^2 M<.0151u$. The change in $\cos\Phi$ is at most $.136(.0151)u$ and $\cos\Phi_{\rm start}>.99$. Integrating both rows of interest gives
$$
\begin{aligned}
 .99|\Delta s| &\le [.136(.0151)u+3(.21(.112)+.136(.75))(.112)]M,\\
 .515|\Delta d|&\le .0151u+.006|\Delta s|.
\end{aligned}
$$
The second line follows by integrating the partial derivatives of $\eta$ on the straight segment between endpoint shapes. Thus $|\Delta\zeta|<.05u$.

But the first Fourier mode and Cauchy–Schwarz give
$$
 |\Delta\zeta|\ge2(.0659)\sin(\pi u)-
 .0176\pi\sqrt{\tfrac43\sin^2(\pi u)+4u(1-u)\cos(2\pi u)}>.05u .
$$
The squared tail weight is $\sum_{n\ne1}4\sin^2(\pi n u)/(n-1)^2$. Shift the index and use the cosine series of $u^2-u+1/6$ (obtained by integrating twice by parts). The last strict scalar inequality is checked in 390 intervals of width $1/1000$ in [return_check.py](return_check.py), by bounding $\sin\pi u$ by its degree 11 and 9 Taylor polynomials at the endpoints, using $\cos(2\pi u)=1-2\sin^2(\pi u)$, then squaring a positive quantity. The degree-nine upper polynomial at $(355/113)/2$ exceeds one, so it covers the maximum on the last interval even though this rational argument is just past $\pi/2$. Thus all pairwise circular separations are below $.11\tau$. Lift the times to within $.11\tau$ of zero. The extreme lifted times are less than $.22\tau$ apart, so these extremes are themselves less than $.11\tau$ apart.

## 4. A large value of the second coordinate at a lateral tangent

By shape inversion (reflection across the horizontal axis) suppose $\theta>0$ outside this short cluster. The expansion from [pure.md](pure.md) is
$$
 d=-kS\sin(8t+\phi)+e,\qquad k=8a,\quad S>.0685,
$$
where $e$ includes the mean. We show that at some point with $\theta\ge0$ one has $d<-.099$.

If the first harmonic minimum already has $\theta\ge0$, use $|e|\le\sqrt{11.35}\rho$. Otherwise take a closed arc of length $.11\tau$ containing the cluster and the minimum in its interior, with nonnegative heading at both ends. Let $w,1-w$ be the linear interpolation weights of that minimum between the ends. The weighted average of the two negative sine terms is at most
$$
 -k(.0685)\big[1-2(.11\pi)^2w(1-w)\big]
$$
by the quadratic cosine bound. In the weighted average of the errors, the squared norm of the evaluation on harmonic $n$ is multiplied by $1-4w(1-w)\sin^2(.11\pi n)$. From the Fourier calculation in pure.md, using just $n=2,3,4$ to lower bound the improvement, we have
$$
 \sum_{n=2}^4\frac{2(1+k^2 n^2)}{(1-n^2 k (8b))^2}\sin^2(.11\pi n)>4.
$$
The error is therefore at most $\rho\sqrt{11.35-16w(1-w)}$. The tangent-line upper bound on the square root at $11.35$ shows that the sum of these upper bounds is at most its value at $w(1-w)=0$, below $-.099$. Take the smaller endpoint value.

At that point $\Phi\ge .515(.099)$. Hence $\Phi>.0477$ everywhere. If the heading takes negative values, take one negative component. Since $y$ vanishes at both ends, an interior point has $\dot y=0$. Otherwise any zero of the heading is a contact and has $\dot y=0$ by the order-of-contact lemma in [the phase argument](phase.md#order-of-a-heading-return). In either case $\theta\le0$, $\eta<-.0477$, giving $d<-.089$ and $|\theta|<.531(.240)-.0477<.080$. Reflection reverses all three signs together.

## 5. The residual at that time

The identity $\Phi>.0477$ and $\theta\le0$ at our selected point give $|\theta|\le .531|d|-.0477$. Since $|d|\le.24$, we have $|\tan\theta|\le .335|d|$ and $|\tan\theta|<.081$. Moreover $\theta$ and $d$ have the same weak sign. In the physical connection write $A_{x,s},A_{x,d}$ for the two **entries** of the first row, and analogously for the second. On the small angle box,
$$
 |A_{x,s}|\le .14,\quad A_{y,s}\le-.31,\quad
 A_{x,d}=-U s,\quad A_{y,d}=V s d,\quad
 0\le U\le.165,\quad 0\le V\le.049 .
$$
Indeed [return_velocity.py](return_velocity.py) divides the two $d$ numerators by $-(p+q)$ and $(p+q)(p-q)$ respectively, checking divisibility and polynomial bounds $0\le U_0\le.16$, $0\le V_0\le.046$ on $|p|,|q|\le .15$ before converting to $s,d$. The arctangent slope on this interval is at least $.97$. The ratios are interpreted by continuity on each axis. Consequently $A_{y,d}$ and $\tan\theta A_{x,d}$ have opposite weak signs. The equation $\dot y=0$ yields
$$
 .295|\dot s|\le .056|s d|\,|\dot d| .
$$

The time first integral is $e=|D\dot z|^2/\kappa-|z|^2$, constant along the stroke. Indeed compactly supported timing changes do not alter the endpoint. In the autonomous quadratic effort the velocity-linear term cancels from the energy and the displayed identity follows by integration by parts. Averaging $e=|u_z|^2-2u_z\cdot z$ and using $\|u_z\|_2<.131$, $\|z\|_2\le 2.324(.081)$ gives $e<.067$. The rotation-only lower bound for the shape resistance is $D\succeq I/18$: keep $[o^2+(o-\dot\alpha_-)^2+(o+\dot\alpha_+)^2]/6$ in the physical dissipation and minimize over $o$. Hence
$$
 |\dot d|\le18\sqrt{1.36(.104^2+.24^2+.067)}<7.8.
$$
We obtain $|d-a\dot s|\ge |d|(1-a(.056)(.104)(7.8)/.295)>.085$. The two [geometry](return_results.txt) and [velocity](return_velocity.txt) outputs document the scalar and matrix checks.

For convenience the same lateral integral gives a tighter bound on the combination used in a multiplier estimate:
$$
 |y+(p+q)/3|\le .525[.131^2/6+.131(.75)(.112)+.21(.112)^2]
             +1.0225(.104)/3<.055 .
$$
Here $|(p+q)-s|\le .0225|s|$ by the arctangent derivative, and one integrates from the original start along either shorter arc.
