# A rational certificate for a strict upper bound

The infimum in [the main theorem](SOLUTION.md) is strictly below $1.111$. This is a one-sided estimate independent of the proof identifying the limit.

## Antipodal example

Use the triangular approximation in §5 of the main theorem with limiting gaps $x=y=a=2\log(49/24)$, $\rho=1/2$, $D=0$ and $\kappa\to0$. In particular the two physical gaps need not coincide at finite size. The variance $v=1/(4\cosh^2(a/2))$ gives $\sigma^2=v/4$ and $B=2b\cosh(a/2)/a$. Take
$$
 H>0,\qquad H\sigma=c_0=\sqrt{2\log(8/5)}/\pi,\qquad
 \eta=H/2,\qquad \ell=aH=4a c_0\cosh(a/2).
$$
The limit of the template costs along this approximation bounds the infimum above. The physical shift $c$ tends to zero on the circle. Only the zeroth coefficient of $k_z$ survives, so the mean displacement is $Bz/f(s)$. Each fiber consists of two antipodal positions. With $g_{c_0}$ the centered normal density of standard deviation $c_0$, set
$$
 f(s)=\sum_{l\in\mathbb Z}g_{c_0}(s+l),\quad
 g(s)=\sum_{l\in\mathbb Z}(-1)^l g_{c_0}(s+l),\quad
 w=(1+g/f)/2 .
$$
The two masses are $w,1-w$ by the parity of $l$. Write the normalized lifted quantile as $Q_s(t)/\ell=t+h(t)$ with $h$ periodic. Cutting at one of the atoms leaves a step at $w$ and a step between periods, both of height $1/2$. Integrating the two affine pieces of $h$ gives
$$
 \operatorname{Var}_{[0,1]}h
 =\frac1{12}-\frac{w(1-w)}4
 =\frac1{48}+\frac{g(s)^2}{16 f(s)^2}.
$$
For $u=Bz/(\ell f(s))$, the conditional cost in (3) is
$$
  \ell^2 u^2+\ell^2\int_0^1[h(t+u)-h(t)]^2\,dt .
$$
The $z$-average of the last integral is at most twice the displayed variance. By Parseval the centered autocorrelation after averaging is the sum over nonzero harmonics $m$ of $|\widehat h_m|^2\exp(-2\pi^2m^2B^2/(\ell f(s))^2)$, all nonnegative. Including the factor $1/2$ and density $f(s)$ in (4) yields
$$
 L_2(\infty)\le B^2 I/2+\ell^2(1/48+J/16),
 \qquad I=\int_0^1\frac{ds}{f(s)},\qquad J=\int_0^1\frac{g(s)^2}{f(s)}\,ds .
$$

## Link to the exact computation

Unfold the Gaussian sums into Fourier series on a circle of length two. In the basis $e^{\pi i m s}$ the coefficients are $\tau^{m^2}$, $\tau=5/8$, at even $m$ for $f$ and odd $m$ for $g$, zero otherwise. Indeed the Fourier transform at frequency $m/2$ is $\exp(-\pi^2c_0^2m^2/2)$. Keep $|m|\le6$, giving $f_0,g_0$. Either uniform truncation error is bounded by $\varepsilon=2\tau^{49}/(1-\tau^{15})$, using the first omitted index 7.

In [bound5.py](bound5.py), the dictionary `a` holds the coefficients of $1-f_0$. Let $r,s_0$ be the coefficient $\ell^1$ norms of $1-f_0,g_0$, respectively. The script checks $r+\varepsilon<0.31$. For $P=\sum_{k=0}^{14}(1-f_0)^k$ we have
$$
 \|1/f-P\|_\infty\le E=
 \frac{r^{15}}{1-r}+\frac{\varepsilon}{(1-r)(1-r-\varepsilon)} .
$$
Products of these polynomials and $g_0^2$ have only even modes, so their integrals on $[0,1]$ are exactly their constant terms. Thus
$$
 I\le[P]_0+E,\qquad
 J\le[g_0^2P]_0+s_0^2 E+\frac{\varepsilon(2s_0+\varepsilon)}{1-r-\varepsilon}.
$$
All convolutions use rational numbers. For positive $t=(x-1)/(x+1)<1$, twice the sum of $t^j/j$ over odd $j$ through 49 bounds $\log x$ from below, with remaining error at most $2t^{51}/(51(1-t^2))$. Use the upper bound in $\ell^2$, and the lower bound for the denominator in $B$. The factor $2\cosh(a/2)=49/24+24/49$ is exact. The lower bound on $\pi$ uses $16\arctan(1/5)-4\arctan(1/239)$ with 12 and 5 alternating terms respectively, rounded in the required directions.

[Exact output](bound5.txt) gives $I<1.050005346$, $J<0.687623275$ and
$$
               L_2(\infty)<1.110664569<1.111.
$$
The script checks the final inequality on the unrounded fraction. It neither searches for nor certifies optimal parameters.
