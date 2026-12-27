# A frequency-perimeter bound by projection at exit

Zongzheng Zhang, Tsinghua University  
Continuation for [Physics Commons PC-90962](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605)

**Theorem.** Let $\Omega$ be a convex section of area $\pi$, with
$r=P/(2\pi)$, $d=r-1$, $k=\sqrt\omega$ and $x=k/r$. Then
$$
 k d\ge 5/4\quad\Longrightarrow\quad |Q_\Omega|<|Q_B|.
$$
By [the perimeter theorem](heat_extra.md) it suffices to consider
$r<1.06$. Hence $k\ge125/6$, $x\ge(125/6)/1.06$. All the elementary
numerical constants used here are checked in [verify_tail.py](verify_tail.py).

## 1. Projecting before taking absolute values

Use the notation of [the stability note, Section 7](proof.md).
Let $s=i\omega$, $z=k e^{i\pi/4}$, $F=sQ_\Omega/\pi$, $v=1-su_\Omega$,
$h$ be wall distance, $\rho$ the inradius and $\mu=-\Delta h$.
For the probability measure $d\mu/P$ the variable
$t=kh/\sqrt2$ lies in $[0,T]$ with $T=k\rho/\sqrt2$.
Write $L=x/\sqrt2$. We have
$$
 T/L=r\rho>0.74,\quad T>10,\qquad \mathbb E_{\mu/P}t=L/2 .
$$
In fact $\{h>y\}$ plus the disk of radius $y$ is contained in $\Omega$.
Perimeter monotonicity and additivity imply $P(y)\le P-2\pi y$
for $0<y<\rho$, where $P(y)$ is the inner perimeter. Integrating gives
$1\le 2r\rho-\rho^2$ and $r\rho\ge r/(r+\sqrt{r^2-1})$.
The mean follows from the survival function $P(y)/P$ of $h$.

By Section 7 and the exponential integral bound of [Section 11](global.md),
$$
 F=1-\frac{2r}{z}+\frac1{\pi z}\int v e^{-zh}\,d\mu,\qquad
 |F-(1-2r/z)|\le 2\sqrt2/x^2 .
$$
The spectral formula gives $\phi=\arg F\ge0$. By the last bound,
$$
 \phi\le\tan\phi\le
 \frac{\sqrt2/x+2\sqrt2/x^2}{1-\sqrt2/x-2\sqrt2/x^2}<0.09 .
$$
Thus, with $\chi=\pi/4+t+\phi$ and $f=e^{-t}\operatorname{Re}(e^{-i\chi}v)$,
$$
 |F|\le |1-2r/z|+\frac2x\mathbb E_{\mu/P}f.                 \tag{T1}
$$

## 2. A one-dimensional upper bound

Start Brownian motion of generator $\Delta$ at the point in question.
If $\tau$ is its first exit time, $v=\mathbf E e^{-i\omega\tau}$.
This follows by stopping the bounded martingale given by the interior
equation $\Delta v=i\omega v$ with continuous boundary value one,
first in compact subdomains, then at exit. The exit time is finite
almost surely since the domain is bounded. Convexity provides a
supporting line at distance $h$. If $Y$ is $\omega$ times its first
hitting time, $\omega\tau\le Y$ and reflection gives
$$
 \mathbf P(Y\ge b)=\operatorname{erf}(t/\sqrt{2b}),\qquad b>0 .
$$
For a cell $\ell\le t\le h_1$ of width $1/500$ up to $1.8$, put
$u=\pi/4+\ell$, $c=\pi/4+h_1+0.09$, $y_j=ju/64$.
Then $u\le\chi\le c$ and $u+c<2\pi$.
For $0\le y\le u$, exceeding the level $\cos y$ requires
$Y\ge 2\pi-c-y$. Bounding the contribution between levels
$\cos y_j$ and $\cos y_{j-1}$ by its height times the probability of
exceeding the lower level yields
$$
 \mathbf E\cos(\chi+\omega\tau)\le
 S=\cos u+\sum_{j=1}^{64}(\cos y_{j-1}-\cos y_j)
 \operatorname{erf}\left(\frac{h_1}{\sqrt{2(2\pi-c-y_j)}}\right).
$$

Independently the circular average of $v$ at radius $h$ about the
starting point is $I_0(zh)$ times its central value. This follows
from the radial equation at smaller radii and continuity. Since
$|v|\le1$,
$$
 |v|\le |I_0(zh)|^{-1}\le (1+t^4/8)^{-1/2}=:b(t).
$$
Indeed the product series for the squared modulus has terms
$(kh/2)^{4j}/((2j)!(j!)^2)$, by taking the middle coefficient
in $(1-X)^{2j}(1+X)^{2j}$. Keep the first two.

Define $g$ on cells of width $1/500$ from $0$ to $6$ by the constant
$e^{-\ell}\min(b(\ell),S)$ through $1.8$, and $e^{-\ell}b(\ell)$
thereafter. Beyond $6$ take $g(t)=e^{-t}b(6)$. All finite $S$ are
positive as checked by the verifier. We may at all points cap this
majorant by $e^{-t}$. Thus $f\le g$, $0\le g\le e^{-t}$.
All finite cell bounds in the verifier use the uncapped values.

## 3. Averaging over inner parallel curves

Set $A=0.462$. For every $0\le a\le T-1$ we claim
$$
                  \int_a^T g(t)\,dt\le A(1-a/T)^2 .        \tag{T2}
$$
For $0\le a\le1$ the verifier sums the rectangular bounds from the
left endpoint of the cell containing $a$ to infinity and checks the
right side at its right endpoint with $T=10$. The cell ending at $1$
includes $1$. For $1\le a\le T-1$, use $e^{-a}$ as an integral bound.
The maximum of $e^{-a}/(1-a/T)^2$ occurs at an endpoint by log
convexity. Both $e^{-1}/0.9^2$ and $T^2 e^{1-T}\le100e^{-9}$ are
less than $A$.

The law of $t$ is a mixture of uniform laws on $[a,T]$, including
a possible point mass at $a=T$. Indeed its survival function is
concave before $T$ by concavity of inner perimeter as in Section 11.
Thus the density $p$ there is nondecreasing. A mixing mass $Tp(0+)$
at zero and the measure $(T-a)\,dp(a)$ on $(0,T)$ reproduce this
density by integration, with the possible atom at $T$ added separately.
There is no mass at zero. If $a$ has the mixing law, then
$\mathbf E(a+T)=L$ by the mean identity. By (T2) the conditional
mean of $g$ is at most $A(T-a)/T^2$ when $a\le T-1$, and at
most $e^{1-T}$ otherwise. Hence
$$
 L\mathbb E_{\mu/P} f\le A\frac{L(2T-L)}{T^2}+Le^{1-T}
 < A+0.002=0.464 ,
$$
using $L<T/0.74$. No boundary regularity is needed.

## 4. Comparison with the disk

For clarity we extend the disk estimate of Section 11 down to
$k\ge125/6$. Its Riccati remainder $W=D-z+1/2$ satisfies $|W(1)|\le2$.
Integrating the equation there from $1$ and splitting at $k/2,4k/5$
gives
$$
\begin{aligned}
 |W(k)|&\le2\sqrt k\,e^{-(k-1)/\sqrt2}
   +\int_1^k\frac{\sqrt k}{4s^{3/2}} e^{-(k-s)/\sqrt2}\,ds\\
 &\le 2\sqrt k\,e^{-(k-1)/\sqrt2}
 +\frac{\sqrt{2k}}4e^{-k/(2\sqrt2)}
 +\frac1k e^{-k/(5\sqrt2)}
 +\frac{\sqrt2}{4k}(5/4)^{3/2}<0.03 .
\end{aligned}
$$
Each summand decreases in this range. Thus $|F_B|\ge
1-\sqrt2/k+0.94/k^2$ as before. By (T1) and
$1/(1-\sqrt2/x)<1.078$,
$$
 |F|\le1-\sqrt2/x+(1.078+2\sqrt2\cdot0.464)/x^2 .
$$
Since $1.06^2(1.078+2\sqrt2\cdot0.464)-0.94<5\sqrt2/4\le
\sqrt2 k d$, strict comparison follows. The [run record](verify_tail-output.txt)
uses 112-bit Arb balls with python-flint 0.9.0 and assertions enabled.
