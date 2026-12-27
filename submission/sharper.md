# Smaller explicit cutoffs from a radial extension

Zongzheng Zhang, Tsinghua University  
Further bounds for [PC-90962](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605)

We sharpen (W1) in [the explicit window proof](explicitwindow.md). All
its notation is retained. For a convex nondisk of area $\pi$, set
$k=\sqrt\omega$ and $d=P(\Omega)/(2\pi)-1$.

**Theorem.** Each of the following implies $|Q_\Omega|<|Q_B|$.
$$
 \begin{array}{ll}
  d\le2\cdot10^{-12} &\text{at every frequency},\\
  d\le2\cdot10^{-9} & k\ge128,\\
  \omega\ge1.9\cdot10^{10} &\text{for every convex section}.
 \end{array}                                                     \tag{R1}
$$
We will prove a more flexible graph test. For $k\ge28$ put
$\tau=1$ if $k\ge128$, and $\tau=0.1$ otherwise. Suppose that
about some origin the radial function $1+f$ has zero first
harmonic and satisfies
$$
      \|f\|_\infty\le0.00072\tau,\qquad
      \|f'\|_\infty\le0.0072\tau .                                \tag{R2}
$$
Then a nondisk satisfies strict comparison. We use (W3), but
no smallness assumption on perimeter is needed for this test.

## 1. Costs of two different derivatives

Again put $f=g+b$, $\sigma=\langle g^2\rangle$ and let $N$ be as in
(W4). Use $t=-\log\rho$ and the map of §3 of the explicit window
proof, now with
$$
 h(t,\theta)=\int_{\mathbb R} f(\theta+ty)\frac{2\,dy}{\pi(1+y^2)^2}.
$$
The kernel has mass one and first absolute moment $2/\pi$. Its
Fourier multiplier is $S(x)=(1+|x|)e^{-|x|}$ by direct inverse Fourier
integration of the exponential. Hence, with $z_1=(h_t^2+h_\theta^2)^{1/2}$,
$$
 |h|\le0.00072\tau,\qquad |h_t|\le0.00459\tau,\qquad z_1\le0.00854\tau .
$$
The map is again bi-Lipschitz by the derivative formula there.
Use $y_0=v_0$ and define
$$
 U_f^2=\int_B\left((z_1^2+h^2)|\nabla y_0|^2
               +(8h^2+2h_t^2) k^2 |y_0|^2\right).
$$
For $k\ge28$, the disk barrier in the proof of (IB2) of
[the perimeter estimate](innerband.md) yields
$|D_0-k e^{i\pi/4}+1/2|\le0.225/k$.
Consequently $|D_0|^2\le1.01k^2$ and
$\max(\operatorname{Re}D_0,\operatorname{Im}D_0)\le0.72k$.
These last two parts of $D_0$ are the separate radial integrals
of $|\nabla y_0|^2$ and $k^2|y_0|^2$ with measure $\rho\,d\rho$,
by integration by parts. Also $|\nabla y_0|\le|D_0|$ and $|y_0|\le1$.

For a unit Fourier coefficient of absolute degree $n\ge2$, the
two weights in $U_g^2$ are
$$
 \begin{aligned}
  &n^2(S(nt)^2+S'(nt)^2)+S(nt)^2,\\
  &8 S(nt)^2+2n^2 S'(nt)^2 .
 \end{aligned}
$$
On the positive half-line $S^2+(S')^2\le1$ by differentiation,
$|S'|\le1/e$ and the integrals of $S^2,(S')^2$ are $5/4,1/4$.
Therefore the cost per squared coefficient in $U_g^2/(\pi k^2)$
is at most the smaller of
$$
 \begin{aligned}
 &1.44(1+2/e^2+9/n^2)n^2/k,\\
 &2\left(1.01(1.5+1.25/n^2)+0.5+10/n^2\right)n .
 \end{aligned}                                                   \tag{R3}
$$
Use the integrated energy for the first and the pointwise energy
with $\rho\,|d\rho|\le dt$ for the second. For $n>10$ the sum of
the two prefactors is below $6.3$, so the minimum is at most
$6.3 n^2/(k+n)$. For $n\le10$ the first prefactor times $1+10/k$
is below $5.5$ at $k\ge128$, and below $6.9$ at $k\ge28$.
By orthogonality and the constant mode estimate
$U_b^2/(\pi k^2)\le12.96 b^2/k\le3.5\sigma N$, we have
$$
 U_f^2=U_g^2+U_b^2\le
 \begin{cases}6.4\pi k^2 N & k\ge128,\\7\pi k^2 N & 28\le k<128.\end{cases}
                                                                    \tag{R4}
$$
Here $\sigma\le(0.00072\tau)^2$, $|b|\le\sigma$ and
$4\sigma/(k+2)\le N$ as before.

## 2. Operator remainder

Use the notation of (W5), with $e_1$ denoting the radial basis vector.
The triangular derivative matrix now gives the exact identities
$$
 \begin{aligned}
 J&=(1+h)(1+h-h_t),\qquad
 P_1=\begin{pmatrix}h_t & -h_\theta\\-h_\theta & -h_t\end{pmatrix},\\
 P-I&=\frac{P_1}{1+h}+\frac{z_1^2}{J}e_1 e_1^T,\qquad
 P_2=-hP_1+z_1^2e_1 e_1^T.
 \end{aligned}
$$
Since $\|P_1\|=z_1$ and $J>0.993$,
$$
 \begin{aligned}
  \|P-I-P_1\|&\le0.0094\tau z_1,\\
  \|P-I-P_1-P_2\|&\le0.0066\tau(z_1^2+h^2).
 \end{aligned}
$$
Indeed the first coefficient can be bounded by
$0.00072/0.99928+0.00854/0.993$. For the second use
$h^2 z_1/(1+h)+z_1^2|1-J|/J$ with
$|1-J|\le0.00604\tau$ and $|h|z_1\le(h^2+z_1^2)/2$.
For $J$ the first two coefficients are $2h-h_t$ and $h(h-h_t)$,
bounded by $\sqrt{8h^2+2h_t^2}$ and $0.00072\tau$ times that
square root, respectively.

Thus $\|T_f-T_0\|\le0.0087\tau$, $\|T_f^{-1}\|\le1.44$,
$\|\ell_1\|\le U_f$ and $\|\ell-\ell_1\|\le0.0094\tau U_f$.
In (W5) the direct error, two load changes and inverse change now give
$$
 |R|\le(0.0066+0.0094\cdot2.01\cdot1.44+
                  1.44\cdot1.42\cdot0.0087)\tau U_f^2
       <0.052\tau U_f^2 .
$$
For the constant mode the quadratic value costs at most $5U_b^2$
by the displayed coefficients and the inverse estimate. The change
from $b$ to $-\sigma/2$ in the linear term still costs at most
$7.2\pi k\sigma^2$. Together these changes cost at most
$20\sigma N$ after division by $\pi k^2$. The same rotational
invariance and density argument used for (W6) applies to this kernel
by (R3). Using $k^4|Q_B|\ge\pi k^2(1-2|D_0|/k^2)$ we obtain
$$
 |R'|\le
 \begin{cases}
 (0.052\cdot6.4+20\sigma)N/0.98<0.35N & k\ge128,\\
 (0.0052\cdot7+20\sigma)N/0.91<0.041N & 28\le k<128 .
 \end{cases}
$$
Therefore $Z=1-Q_\Omega/Q_B$ satisfies
$\operatorname{Re}Z\ge0.031N$ and $|Z|\le11N$ by (W3).
Since $0<N\le(0.0072\tau)^2/k<10^{-5}$, the strict comparison follows.

## 3. Converting perimeter to a graph

We give a centering detail useful also for other classes of sections.
If the radial function about the current origin differs from one by
at most $\epsilon\le0.0002$, the logarithmic potential used in §2
of the explicit window proof has gradient of norm at most $4\epsilon$
at zero. This follows by integrating against the absolute cosine in
each direction. The difference of this gradient field and the disk
field $\pi p$ has Lipschitz constant at most
$4\pi\epsilon/(0.5-\epsilon)^2$ for $|p|\le1/2$ by differentiating
the kernel on the annulus. Thus its potential has an interior minimum
there, as the full gradient points out on $|p|=1/2$. At the minimum,
$$
 |p|\le\frac{4\epsilon}{\pi-4\pi\epsilon/(0.5-\epsilon)^2}
       \le 1.30\epsilon .
$$
Here the minimized potential is that of the section itself. About
this point the first harmonic vanishes.

For $d\le2\cdot10^{-9}$ use the arclength construction of the
explicit window proof through its angle estimate. The same estimates
apply with $\epsilon=4\sqrt d\le0.0002$, except that the preliminary
angle bound is now $0.04$ since $1-8\sqrt d>\cos(0.04)$.
The factor $0.99$ in the quadratic chord estimate remains valid.
In particular $|\alpha(t)-t|\le(30\pi d/0.99)^{1/3}\le4.6d^{1/3}$.
After the new centering,
$$
 \|f\|_\infty\le9.2\sqrt d,\qquad
 \|f'\|_\infty\le(1+9.2\sqrt d)
                  \tan(4.6d^{1/3}+19\sqrt d).
$$
Indeed the boundary point in the new coordinates differs from
$e^{it}$ by at most $9.2\sqrt d$. Direct substitution gives (R2)
for $d\le 2\cdot10^{-9}\tau^3$.
This proves (R1) for $k\ge28$ in the indicated small-perimeter
ranges. For smaller $k$ use (U7) in [the resonance estimate](uniform.md).
Finally $\omega\ge1.9\cdot10^{10}$ forces $k\ge128$ and either
$d\le2\cdot10^{-9}$ or $\omega d>38$, proving the universal claim
by (IB1).
