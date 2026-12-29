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

## Independent enclosure in a real polynomial basis

A second proof of the numerical estimate is [independent6.py](independent6.py). It does not import the first computation and uses different truncation orders, polynomial arithmetic and elementary-function bounds. Write $X=2\cos(\pi s)$, $T_0=2,T_1=X$ and $T_{j+1}=XT_j-T_{j-1}$. Then $T_j=2\cos(j\pi s)$. The two terms with indices $+j,-j$ in a Fourier series above combine to $\tau^{j^2}T_j$. Now keep $j\le8$. With denominator $8^{64}$ all coefficients in the ordinary polynomial basis are integers after scaling. For integer $i\ge0$,
$$
 \int_0^1 X^{2i}\,ds=\binom{2i}i,\qquad
 \int_0^1 X^{2i+1}\,ds=0 .
$$
This follows by the binomial expansion into exponentials for even powers, and reflection $s\mapsto1-s$ for odd powers.

Reuse $f_0,g_0,r,s_0$ with this new truncation. The uniform omitted tail is now $\varepsilon=2\tau^{81}/(1-\tau^{19})$. Put
$$
 A_0=1-f_0,\quad P=\sum_{j=0}^{29} A_0^j,\quad
 T=\frac{r^{30}}{1-r},\qquad D_0=\frac{\varepsilon}{(1-r)(1-r-\varepsilon)},\quad
 D_1=s_0^2D_0+\frac{\varepsilon(2s_0+\varepsilon)}{1-r-\varepsilon}.
$$
With $I_0=\int P$ and $J_0=\int g_0^2 P$ computed by integer Horner iteration and these moments, one has
$$
 I_0-D_0\le I\le I_0+D_0+T,\qquad
 J_0-D_1\le J\le J_0+D_1+s_0^2 T .
$$
The one-sided remainder comes from $1/f_0-P=A_0^{30}/f_0\ge0$. The other error terms come from replacing $f_0,g_0$ by $f,g$.

For $0<t<1$ the sum through degree 27 of $\exp t$ is a lower bound, and adding $(t^{28}/28!)/(1-t/29)$ gives an upper bound by the term ratios. The script tests both endpoints of each logarithm enclosure against these inequalities. It also uses $\pi/4=\arctan(1/2)+\arctan(1/3)$ by the tangent addition formula, with the 32- and 33-term alternating sums. Set $d=49/24+24/49$, $t=\log(49/24)$, $u=\log(8/5)$. Thus $B^2=(bd/(2t))^2$ and $\ell^2=32t^2d^2u/\pi^2$.

The [resulting enclosure](independent6.txt) for the **right-hand side** $U=B^2I/2+\ell^2(1/48+J/16)$ gives
$$
       1.110664531758<U<1.110664531759 .
$$
Consequently $L_2(\infty)<1.110664531759$. The lower endpoint is a lower bound on this particular estimate only. Neither endpoint specifies the optimum.
