# Explicit bounds for the remaining frequency window

Zongzheng Zhang, Tsinghua University  
A quantitative supplement to [the stability proof](proof.md) for [PC-90962](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605)

Let $\Omega$ be a bounded open convex section of area $\pi$, $B$ the
unit disk, $Q_\Omega$ the integral of the Dirichlet solution of
$(-\Delta+i\omega)u=1$, $k=\sqrt\omega$ and $d=P(\Omega)/(2\pi)-1$.
We give conservative values for two previously unspecified cutoffs.

**Theorem.** For a nondisk, $|Q_\Omega|<|Q_B|$ under any one of
$$
 \begin{array}{ll}
  d\le10^{-15} & \text{at every frequency},\\
  d\le4\cdot10^{-13} & k\ge128,\\
  \omega\ge 9.5\cdot10^{13} & \text{for every convex section}.
 \end{array}                                                    \tag{W1}
$$
Together with [the low-frequency estimate](mixedband.md),
[the perimeter comparison](contact.md) and
[the inverse-frequency bound](innerband.md), any unresolved nondisk must satisfy
$$
  17<\omega<9.5\cdot10^{13},\qquad
  10^{-15}<d<\min(0.04,0.225/k,38/\omega).
                                                                 \tag{W2}
$$
For $k\le28$ it must also have $\omega d>0.044$ and
$\omega\mu>0.18$ in the notation of [the resonance estimate](uniform.md).
For $k\ge128$ it must have $d>4\cdot10^{-13}$. This still leaves a large
window of frequencies and shapes.

## 1. Constants in the quadratic variation

We give a direct argument for $k\ge28$. Use $s=i k^2$, $z=e^{i\pi/4}k$,
$v_j(\rho)=I_j(z\rho)/I_j(z)$, $D_j=v_j'(1)$,
$A=(D_2+2)/(D_1+1)$ and $w_m=m^2/(k+m)$. For $m\ge2$,
$$
 c w_m\le\operatorname{Re}(A(D_m-D_1))
       \le |A(D_m-D_1)|\le 5 w_m,\quad
 c=\begin{cases}0.036&28\le k<128,\\0.20&k\ge128.\end{cases}       \tag{W3}
$$

Here are the constants in the argument of §3 of the stability proof.
With $t=-\log\rho$, $V_j(t)=v_j(e^{-t})$,
$\lambda_j=\sqrt{j^2+ik^2}$ in the first quadrant and
$E_j=e^{-\lambda_j t}$, the same Wronskian and energy bounds give
$$
 |D_j-\lambda_j|\le4,\qquad
 \|e^{-t}(V_j-E_j)\|_2\le2.4 k^{-3/2},\qquad j\ge1 .
$$
In fact $a_j=\operatorname{Re}\lambda_j\ge k/\sqrt2$, so
$\sqrt2 k/\sqrt{a_j(a_j^2-1)}\le2.4/\sqrt k$ already at $k\ge28$.
With norms in $dt$, (6) of that proof gives
$\|e^t V_m\|_2\le\sqrt3(2^{-1/4}+2.4/k)/\sqrt k\le1.61/\sqrt k$.
Also $\|e^t E_1\|_2\le0.87/\sqrt k$. Hence with
$\Lambda=\lambda_m+\lambda_1$, (9) gives
$$
 \left|\frac{D_m-D_1}{m^2-1}-\frac1\Lambda\right|
 \le 2.4(1.61+0.87)/k^2<6/k^2 .
$$
In particular taking $m=2$ improves the phase estimate to
$$
 |A-1|\le \frac{1+3(1/(\sqrt2 k)+6/k^2)}{k-5}
  \le\begin{cases}0.048& k\ge28,\\0.009& k\ge128.\end{cases}
$$

For $m\le1.4k$ we have
$\sqrt2 k\le|\Lambda|\le\min(2.49k,2.001k+m)$, since
$|\lambda_m|=(m^4+k^4)^{1/4}\le m+k$.
The relative error in replacing $A(D_m-D_1)$ by $(m^2-1)/\Lambda$
is at most $0.048+1.048\cdot2.49\cdot6/28<0.608$,
or below $0.13$ for $k\ge128$. Since $|\arg\Lambda|\le\pi/4$,
the lower constant can be taken to be
$0.75(1/\sqrt2-0.608)/2.001$ or $0.75(1/\sqrt2-0.13)/2.001$,
respectively. The absolute upper constant is at most
$1.608\cdot2.4/\sqrt2$.

For $m>1.4k$, use (7) of the stability proof and $|D_1|\le Lk$
with $L=1.145$ or $1.032$ respectively, by the bound on $D_1-\lambda_1$.
Then $\operatorname{Re}(D_m-D_1)\ge(1-L/1.4)m$ and
$|D_m-D_1|\le(1+1/(2\cdot1.4^2)+L/1.4)m\le2.08m$.
Subtracting $2.08|A-1|m$ in the real part proves (W3), since
$m/(1+1/1.4)\le w_m\le m$.

## 2. Centering and the slope

In what follows take $0<d\le4\cdot10^{-13}$. Write
$\gamma(t)=\sum c_j e^{ijt}$ for the positively oriented arclength
parametrization with speed $r=1+d$ on a period $2\pi$. Translate
to $c_0=0$ and rotate to $c_1\ge0$. Area and length give
$$
 \sum j|c_j|^2=1,\qquad \sum j^2|c_j|^2=r^2,\qquad
 \sum_{j\ne0,1}j^2|c_j|^2\le2(r^2-1)\le4.01d.
$$
The last inequality uses $j^2\le2j(j-1)$ on those indices.
In particular $|1-c_1|\le5d$. By Cauchy–Schwarz with
$\sum_{j\ne0,1}1/j^2=\pi^2/3-1$ we have
$\sup|\gamma(t)-e^{it}|\le4\sqrt d$. The section lies between
the centered disks of radii $1\pm4\sqrt d$ by the support inequalities.

Let $\alpha(t)$ be a nondecreasing lift of the exterior normal angle,
so $\gamma'=ri e^{i\alpha}$ almost everywhere. Every supporting
normal at $\gamma(t)$ makes angle less than $0.01$ with $e^{it}$,
since its dot product with $e^{it}$ is at least $1-8\sqrt d$.
We may take $|\alpha-t|<0.01$ throughout, as the entire normal cone
obeys that bound modulo $2\pi$ and the lift traverses each jump
along this cone. Parseval gives
$$
 \left\langle|e^{i\alpha}-e^{it}|^2\right\rangle
        =2(1-c_1/r)\le5d .
$$
Here $1-(c_1/r)^2\le4.01d$ from the last sum.
A positive deviation $b=\alpha(t)-t$ persists forward at least
as $b-u$ for $0\le u\le b$. A negative deviation has the analogous
backward bound. Thus $10\pi d\ge0.99|b|^3/3$ and
$|\alpha(t)-t|\le5d^{1/3}$.

Choose a new origin $p$ minimizing $\int_\Omega\log|x-p|\,dx$ on
$|p|\le1/2$. Its gradient is $\int_\Omega(p-x)/|p-x|^2\,dx$,
equal to $\pi p$ for the disk by circular averaging. The difference
comes from an annulus of area $16\pi\sqrt d$ at distance at least
$0.49$ from $p$. This also justifies differentiating after subtracting
the disk integral. The gradient points outward on $|p|=1/2$, so
the minimum is interior and $|p|\le33\sqrt d$. The zero gradient
in polar coordinates about $p$ means the radial graph $1+f$ has
vanishing first harmonic. We have $|f|\le37\sqrt d$ and
$|\arg(\gamma(t)-p)-t|\le75\sqrt d$ modulo $2\pi$.
Thus $|f'|\le6d^{1/3}$ by multiplying the radius by the tangent
of the angle between radius and normal. The graph is Lipschitz
by convexity and the inner disk bound.

Write $f=g+b$, where $g$ has mean zero and $\sigma=\langle g^2\rangle$.
By area, $b=\sqrt{1-\sigma}-1$, $|b|\le\sigma\le37^2d$,
and $\|g\|_\infty\le74\sqrt d$.

## 3. A radial extension with explicit energy

Put $t=-\log\rho$ again. On the unit disk use the map
$$
 T(\rho,\theta)=\rho(1+h(t,\theta))e_\rho,\qquad
 h(t,\theta)=\tfrac12\int_{-1}^1 f(\theta+ty)\,dy .
$$
In the orthonormal polar frame,
$$
 M=D(T-\mathrm{Id})=
 \begin{pmatrix} h-h_t & h_\theta\\0 & h\end{pmatrix},\qquad
 |M|_{\rm F}\le\eta=8d^{1/3}<0.0006 .
$$
This Frobenius bound holds for $g$ as well, since
$|h_t|\le3d^{1/3}$, $|h_\theta|\le6d^{1/3}$ and
$74\sqrt d\le0.64d^{1/3}$. The map extends at zero by continuity,
is bi-Lipschitz by the derivative bound, and has the required image
by radial monotonicity.

Write $y_0=v_0$. We have $D_0=ik^2/(D_1+1)$, so $|D_0|\le1.22k$,
$|y_0|\le1$ and $|y'_0|=|D_0v_1|\le1.22k$ by subharmonicity.
Integration by parts gives
$$
 \int_0^1 (|y_0'|^2+k^2|y_0|^2)\rho\,d\rho
      =\operatorname{Re}D_0+\operatorname{Im}D_0<1.8k .
$$
Define
$$
 W_f^2=\int_B|M|_{\rm F}^2(|\nabla y_0|^2+k^2|y_0|^2),\qquad
 N=\sum_{|m|\ge2} w_{|m|}|g_m|^2 .
$$
Then
$$
 \frac{4\sigma}{k+2}\le N\le\frac{36d^{2/3}}{k},\qquad
 W_f^2=W_g^2+W_b^2\le27\pi k^2 N .                                \tag{W4}
$$
The first pair follows from the weights and the derivative bound.
For a unit Fourier coefficient with $n=|m|\ge2$, put
$S(x)=\sin(x)/x$. The squared Frobenius factor is
$$
 L_n(t)=|S(nt)-nS'(nt)|^2+(n^2+1)S(nt)^2\le2.25 n^2
$$
since $|S'|\le1/2$ by averaging exponentials. Also
$\int_0^\infty L_n\,dt=\pi/n+2\pi n/3+1\le3.4n$ by Parseval
for the uniform measure on $[-1,1]$ and its first moment, and
integration of the cross term. Use either the integrated energy
or the pointwise bound $2.5k^2$ and $\rho\,d\rho=-e^{-2t}dt$.
The cost in $W_g^2/(\pi k^2)$ is at most
$2\min(4.05n^2/k,8.5n)\le26w_n$ per squared coefficient.
Orthogonality gives the sum. Finally $M_b=bI$, so
$W_b^2/(\pi k^2)\le7.2 b^2/k\le2\sigma N$. This proves (W4).

## 4. The cubic error and strict comparison

Use the bilinear energy of §5 of the stability proof, on functions
with trace one. In detail, with $J=\det(I+M)$ and
$P=J(I+M)^{-1}(I+M)^{-T}$ put
$$
 a_f(y,v)=\int_B(P\nabla y\cdot\nabla v+sJyv),\qquad
 \mathcal L_f=a_f(y_f,y_f),\qquad y_f=(1-su)\circ T.
$$
The solution is stationary under zero-trace variations and
$Q_\Omega=\pi/s-\mathcal L_f/s^2$. In two dimensions $J=1+\operatorname{tr}M+\det M$
and the adjugate formula gives
$$
 \begin{aligned}
 P_1&=(\operatorname{tr}M)I-M-M^T,\qquad P_2=MM^T-(\det M)I,\\
 P-I-P_1&=(P_2-(\det M)P_1)/J .
 \end{aligned}
$$
For $x=|M|_{\rm F}\le\eta$, the operator norms of $P_1,P_2$ are
at most $\sqrt2 x,1.5x^2$, respectively. Indeed $P_1$ is symmetric
traceless with squared eigenvalue $(M_{11}-M_{22})^2+(M_{12}+M_{21})^2$.
Using $|J-1|\le\sqrt2 x+x^2/2$ gives
$$
 \|P-I\|\le1.5x,\quad
 \|P-I-P_1\|\le1.6x^2,\quad
 \|P-I-P_1-P_2\|\le3\eta x^2 .
$$
The same bounds apply to the scalar $J$ and its homogeneous terms.

Use the energy norm $\|v\|_k^2=\int_B(|\nabla v|^2+k^2|v|^2)$.
On zero-trace functions denote the operators of the forms by
$T_f,T_0$, and their homogeneous form terms by $a_1,a_2$.
The inverse norm for $T_0$ is at most $\sqrt2$, by rotating the
form by $-\pi/4$ and using the conjugate test. Thus
$\|T_f^{-1}\|\le1.42$ since $\|T_f-T_0\|\le1.5\eta$.
Define $\ell=(a_f-a_0)(y_0,\cdot)$ and $\ell_1=a_1(y_0,\cdot)$.
Their dual norms are bounded by $1.5 W_f,\sqrt2 W_f$ and their
difference by $1.6\eta W_f$. Stationarity gives the exact formula
$\mathcal L_f=a_f(y_0,y_0)-\ell(T_f^{-1}\ell)$, whence
$$
 \mathcal L_f-\mathcal L_0=
 a_1(y_0,y_0)+a_2(y_0,y_0)-\ell_1(T_0^{-1}\ell_1)+R,\qquad
 |R|\le18\eta W_f^2 .                                              \tag{W5}
$$
Indeed the direct coefficient error costs $3\eta W_f^2$, replacing
both loads costs at most $3\cdot1.42\cdot1.6\eta W_f^2$, and
the inverse identity adds at most $2\cdot1.42^2\cdot1.5\eta W_f^2$.

Rotational invariance implies the linear term depends only on $b$
and there is no quadratic cross term between $g$ and $b$, by averaging
rotates of $g$. The quadratic value on $b$ is bounded by $5W_b^2$.
The linear functional on constants has norm at most $7.2\pi k$
by $P_1(bI)=0$ and the integrated disk energy. Replacing $b$ there
by $-\sigma/2$ costs at most $7.2\pi k\sigma^2$, since $2b+b^2=-\sigma$.
These retained terms give exactly the area-preserving quadratic
coefficient (4) in the stability proof. To see this first apply
(W5) along $\tau g+\sqrt{1-\tau^2\sigma}-1$ for fixed trigonometric
polynomials and identify the second coefficient as $\tau\to0$.
Here the expansion uses only smallness of $M$, with its actual norm
bound in place of $\eta$. Pass to general $g$ by Fourier approximation
in $H^1$, since (W4) bounds the quadratic forms continuously in that
norm and (W3) controls the series.

By the disk identity in (3),
$k^4|Q_B|\ge\pi k^2(1-2|D_0|/k^2)\ge0.91\pi k^2$.
Consequently
$$
 \frac{Q_\Omega}{Q_B}=1-2\sum_{|m|\ge2}
       A(D_{|m|}-D_1)|g_m|^2+R',\qquad |R'|\le600\eta N .           \tag{W6}
$$
Indeed after division by $\pi k^2$ the three error bounds above
sum to at most $(486\eta+12\sigma)N$, and $\sigma\le\eta$.

For $28\le k<128$ use $d\le10^{-15}$, hence $600\eta\le0.048$.
For $k\ge128$ use $d\le4\cdot10^{-13}$, hence $600\eta<0.36$.
Thus in both cases $Z=1-Q_\Omega/Q_B$ satisfies
$\operatorname{Re}Z\ge0.024N$ and $|Z|\le11N$. Since $0<N<10^{-8}$
by (W4) for a nondisk in these ranges,
$1-|1-Z|^2\ge(0.048-121 N)N>0$.

For $k\le28$ the first line of (W1) follows from (U7) of the
resonance estimate. For $\omega\ge9.5\cdot10^{13}$ we have $k\ge128$
and either $d\le4\cdot10^{-13}$ or $\omega d>38$, where (IB1)
applies. This proves the last line and completes (W1).
