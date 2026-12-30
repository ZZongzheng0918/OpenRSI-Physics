# PC-91374 · The exact exponent for detecting a drift in any of d phases

Research manuscript for [Physics Commons PC-91374](https://openrsi.foundation/openrsi-physics/commons/p/PC-091374/) · [local statement](../problem.json)

## Theorem

Let $p\in(0,1)$ be a fixed required probability of silence at zero. Write $\varepsilon_p(N,\delta)$ for the infimum, over allowed $N$-photon strategies satisfying this requirement, of the largest probability of silence when $\max_j|\theta_j|_{\mathbb T}\ge\delta$. Here $|s|_{\mathbb T}$ denotes distance to $2\pi\mathbb Z$. For every integer $d\ge1$ the limits exist and
$$
 \boxed{\displaystyle
 \lim_{X\to\infty}\lim_{N\to\infty}
 -X^{-1}\log\varepsilon_p(N,X/N)=\frac{2}{L_d},\qquad
 L_d=\min_{0<u<\pi/(2d)}\{\tan(du)+\cot u\}.}
$$
This holds both for parallel inputs alone and for all allowed adaptive strategies. In particular it answers the problem with $p=1/2$. The inner limits for the two classes need not be identified with each other in the proof.

**Prior work and contribution.** Huai-Ming Yu posed [#13471](https://github.com/OpenRSI-Foundation/physics-commons/issues/13471), gave the proposed formula, proved its upper bound on the exponent by the regular curve and gave matching lower bounds in dimensions one and two. We reproduce the upper-bound argument from [Yu's proof, §§0–1](https://github.com/hmyuuu/OP/blob/7d74cfafb819b0ac37b64019867faa3536e70d6c/proposals/op-0083-multiphase-drift-alarm-exponent/sources.md) to specify its hypotheses. Yu's [#13709](https://github.com/OpenRSI-Foundation/physics-commons/issues/13709) treats a class of covering patterns and a rate with vanishing false-alarm tolerance. We use the fixed-$X$ replication argument of our [earlier fixed-threshold note](../proof.md). The constructive part in §§3–5 uses one analytic factor per arm, including the reference. The intersection of their boundary intervals controls the miss probability. The concentration of their Fourier transforms on a fixed-total-frequency slice pays for physical normalization. This argument gives the matching rate in every dimension and is independent of the earlier variational characterization.

## 1. The regular-curve obstruction

Set $L=L_d$. The minimum is attained in the interior since the expression diverges at both ends. Its derivative $d\sec^2(du)-\csc^2 u$ strictly increases from negative to positive values, so the minimizer is unique and satisfies $\cos(du)=\sqrt d\sin u$.

One use of the network applies $\operatorname{diag}(1,e^{i\theta_1},\ldots,e^{i\theta_d})$. After purifying the input, retaining all measurement records and applying the square root of the final silence effect, the silent probability is $\|G(\theta)\|^2$ with
$$
 G(\theta)=\sum_{n\in N\Delta\cap\mathbb Z^d} v_n e^{in\cdot\theta},
 \qquad
 \Delta=\{\xi\in\mathbb R^d:\xi_j\ge0,\ \sum_j\xi_j\le1\}.
$$
Indeed each use increments the multi-index by zero or a single coordinate unit, and the controls do not depend on the unknown phases. An unused query can pass through the reference arm. The vectors span a finite-dimensional space even if the ancilla is unrestricted.

With $t_j=(j-1)\pi/d$ for $1\le j\le d$, put
$$
 x_j(t)=-L^{-1}\{\tan(dt)+\cot(t-t_j)\}.
$$
At every real nonpole choose the closest $t_j$ modulo $\pi$. With $v=t-t_j$ reduced modulo $\pi$ we have $0<|v|<\pi/(2d)$, and $|\tan(dv)+\cot v|\ge L$. Hence $\|x(t)\|_\infty\ge1$. The identity
$\sum_{j=1}^d\cot(t-t_j-\pi/(2d))=-d\tan(dt)$ follows by logarithmic differentiation of the product for $\cos(dt)$. Thus $x=\sum_\tau a_\tau\cot(t-\tau)$, with residues $-e_j/L$ at $t_j$ and $\mathbf1/(dL)$ at $t_j+\pi/(2d)$. Their sum vanishes. For $h_\tau=\max(0,\max_j a_{\tau j})$ one has $\sum h_\tau=1/L$.

Inside the unit disk replace $\cot(t-\tau)$ by
$$
 C_\tau(z)=i\frac{ze^{-2i\tau}+1}{ze^{-2i\tau}-1}.
$$
It has these boundary values at $z=e^{2it}$, value $-i$ at zero and imaginary part $-P_\tau(z)$ where $P_\tau=(1-|z|^2)/|1-ze^{-2i\tau}|^2$. Denote the extended curve by $x(z)$, so $x(0)=0$. For fixed $X$ set $\delta=X/N$. The vector
$$
 H(z)=\exp\!\left(-iX\sum_\tau h_\tau C_\tau(z)\right)G(\delta x(z))
$$
is bounded on the open disk for each strategy. Each exponential multiplying $v_n$ has modulus at most one since $n/N\in\Delta$. At the center $\|H(0)\|\ge e^{-X/L}\sqrt p$. On the boundary away from poles its norm is at most one, and at most $\sqrt\varepsilon$ wherever the phases belong to the drift region, with $\varepsilon$ this strategy's worst miss probability. For any fixed nonpole, as $N\to\infty$ all the coordinates $\delta x_j(t)$ eventually lie in $[-\pi,\pi]$. Hence the exceptional fraction $\eta_N$ tends to zero by dominated convergence, independently of the strategy.

Project $H$ onto the direction of $H(0)$ and apply the submean inequality to the log modulus on radii increasing to one. The uniform upper bound for that strategy permits reverse Fatou, including zeros. This gives
$$
 \log p-2X/L\le (1-\eta_N)\log\varepsilon .
$$
Consequently $\liminf_N\varepsilon_p(N,X/N)\ge p e^{-2X/L}$.

## 2. Existence at fixed X

Changing one phase by $h$ changes one network unitary by at most $|h|$ in operator norm. A telescoping expansion for the purified strategy bounds the change of the outcome probability by $2n|h|$ for $n$ uses. Fix $X>0$ and an $n$-use strategy at threshold $X/n<\pi$, with error $\varepsilon$. For large $N$ take $q=\lfloor N/(n+d)\rfloor$ and simulate that strategy at $q\theta$ by repeating each oracle use $q$ times. Parallel inputs admit the same simulation by encoding each arm label into $q$ copies. In a symmetric occupation basis the encoding sends $|m_0,\ldots,m_d\rangle$ to $|qm_0,\ldots,qm_d\rangle$. Decode on the resulting subspace.

For each signal arm also require a separate silent result with amplitude
$$
 D_q(t)=q^{-1}\sum_{j=0}^{q-1}e^{ijt}.
$$
Use $q-1$ photons shared between that signal and the reference in an equal superposition of the $q$ occupations, projecting back onto it. The independent tests use the remaining budget, with any padding assigned to the reference. The joint silence probability at zero is unchanged. For a single parallel occupation register this joint experiment has a direct isometric encoding. A base occupation $n_j$ and filter occupation $0\le r_j<q$ give the signal occupation $m_j=qn_j+r_j$. The quotient and remainder recover both indices, and the reference carries $N-\sum m_j\ge0$ photons since $qn+d(q-1)\le N$. The phases multiply as required, without individual photon labels.

Choose a drifting coordinate with representative $t$ satisfying $X/N\le |t|\le\pi$. If $q|t|\le\pi$, changing this simulated coordinate to the drift region if necessary costs at most $2n(X/n-qX/N)$ in probability. For $q|t|>\pi$ the base error applies if $|qt|_{\mathbb T}\ge X/n$. Otherwise
$$
 |D_q(t)|=\frac{|\sin(qt/2)|}{q|\sin(t/2)|}\le \frac{X}{2n},
$$
because $q|\sin(t/2)|\ge q|t|/\pi>1$. Taking the infimum over base strategies and then the upper limit in $N$ gives
$$
 \limsup_N\varepsilon_p(N,X/N)\le
 \max\{\varepsilon_p(n,X/n)+2dX/(n+d),\ X^2/(4n^2)\}.
$$
Let $n$ tend to infinity along a subsequence realizing the lower limit. This proves existence of $e_p(X)=\lim_N\varepsilon_p(N,X/N)$, which is positive by §1. The argument works separately in each strategy class.

## 3. A boundary window from one factor per arm

Take the minimizing $u$ and write
$$
 b_0=\tan(du),\quad b_1=\dots=b_d=\cot u,\qquad b_0+b_j=L\quad(j\ge1).
$$
For $\operatorname{Im}w>0$ define
$$
 \psi_b(w)=\frac{1}{i\pi}\log\frac{w-b}{w+b}
$$
with argument in $(0,\pi)$, since this real Möbius transformation takes the upper half-plane into itself. Thus $0<\operatorname{Re}\psi_b<1$ and its boundary real part is $\mathbf1_{(-b,b)}$ away from the endpoints. In particular
$$
 \psi_b(i)=\frac2\pi\arctan b,\quad
 \psi_b'(i)=\frac{2ib}{\pi(1+b^2)},\quad
 \psi_b''(i)=-\frac{4b}{\pi(1+b^2)^2}.
$$
The essential identity is $\sum_{j=0}^d\psi_{b_j}(i)=d$, since $\arctan b_0=du$ and $\arctan b_j=\pi/2-u$ for the other arms. Put
$$
 \lambda=\left(\sum_{j=0}^d\frac{2b_j}{\pi(1+b_j^2)}\right)^{-1},\qquad
 \rho_j=\lambda\frac{2b_j}{\pi(1+b_j^2)}.
$$
All $\rho_j>0$ and $\sum\rho_j=1$.

For $T\ge1$ let $f_j(w)=(1-iw)^{-2}\exp(\lambda T\psi_{b_j}(w))$, suppressing $T$ in the notation. Use the boundary values on $\mathbb R$, with values at endpoints immaterial. These functions are bounded and integrable there. Set $x_0=0$ and
$$
 F_T(x)=\frac{e^{-d\lambda T}}{2\pi}
          \int_{\mathbb R} e^{-iTt}\prod_{j=0}^d f_j(t+x_j)\,dt .
$$
If $\max_{j\ge1}|x_j|\ge L$, at least one signal interval $(-b_j-x_j,b_j-x_j)$ is disjoint from the reference interval $(-b_0,b_0)$. Hence at most $d$ of the $d+1$ real parts equal one almost everywhere, and
$$
 \sup_{\|x\|_\infty\ge L}|F_T(x)|\le\frac1{2\pi}\int_{\mathbb R}\frac{dt}{1+t^2}=\frac12. \tag{1}
$$
Here the other rational factors have modulus at most one.

Use the convention $\widehat f(\xi)=(2\pi)^{-m}\int f(x)e^{-i\xi\cdot x}\,dx$ in dimension $m$. Each $\widehat f_j$ is continuous and supported on $[0,\infty)$. Indeed the contour can be shifted to any height $y>0$, with absolute integral bounded by $e^{y\xi+\lambda T}\pi/(1+y)$ before the normalization. For negative $\xi$ let $y\to\infty$. For justification shift first between fixed positive heights, using the quadratic denominator on vertical sides, then approach zero by dominated convergence.

The function $F_T$ is continuous by translation in $L^1$ and boundedness of the remaining factors. It belongs to $L^1(\mathbb R^d)$ by Tonelli applied to the absolute product. Changing variables from $(t,x)$ to $(t,t+x_1,\ldots,t+x_d)$ gives
$$
 B_T(\xi):=\widehat F_T(\xi)
   =e^{-d\lambda T}\prod_{j=0}^d\widehat f_j(\xi_j),
 \qquad \xi_0=T-\sum_{j=1}^d \xi_j . \tag{2}
$$
This is continuous and supported on $T\Delta$. Hence it is integrable and Fourier inversion holds at every $x$.

## 4. The normalization has no exponential loss

We will prove
$$
 F_T(0)\sim W_T:=\int_{\mathbb R^d}|B_T(\xi)|\,d\xi
       \sim C_d\,e^T T^{-1/2},\qquad C_d>0 . \tag{3}
$$
Both assertions matter. The second gives a small error after division by $W_T$, and the first maintains the prescribed silence probability.

Fix one arm, suppress $j$, and write $b=b_j$, $\psi=\psi_b$, $\rho=\rho_j$. Move the Fourier contour to height one and put $w=i+s/\sqrt T$. Then
$$
 \widehat f(T\rho+\sqrt T\,v)
 =\frac{\exp(T\rho+\sqrt T\,v+\lambda T\psi(i))}{\sqrt T}\ I_T(v),
$$
where $I_T$ is the one-dimensional Fourier transform of
$$
 g_T(s)=(2-is/\sqrt T)^{-2}\exp\!\left[
    \lambda T\{\psi(i+s/\sqrt T)-\psi(i)-\psi'(i)s/\sqrt T\}
 \right].
$$
The factor linear in $s$ cancels since $\lambda\psi'(i)=i\rho$. For fixed $s$ the limit is $\tfrac14 e^{-\sigma^2 s^2/2}$ with $\sigma^2=-\lambda\psi''(i)>0$.

We detail the uniform bounds needed on the expanding frequency region. At height one,
$$
 \operatorname{Re}\psi(i+t)=\pi^{-1}
   \{\arctan(b-t)+\arctan(b+t)\}.
$$
This decreases strictly for $t>0$, is even, has strictly negative second derivative at zero and tends to zero at infinity. Fix a small $r>0$. For $|s|\le r\sqrt T$ the exponential in $g_T$ has modulus at most $e^{-c s^2}$ for some $c>0$. Its exponent has first derivative bounded by $C|s|$ and second derivative bounded by $C$ by the Taylor estimate for $\psi'$ at $i$. Hence
$$
 |g_T(s)|+|g_T''(s)|\le C(1+s^2)e^{-c s^2}
 \qquad (|s|\le r\sqrt T).
$$
Outside this region the exponential has modulus at most $e^{-c_r T}$ with $c_r>0$. Both derivatives of $\psi$ are bounded on the entire line of height one. The rational prefactor and its first two $s$ derivatives are bounded by $C/(1+s^2/T)$ for $T\ge1$. Thus the same sum is bounded outside by $C(1+T)e^{-c_rT}/(1+s^2/T)$, whose integral tends to zero. These inequalities imply convergence in $L^1$ of $g_T$ to the displayed Gaussian and a uniform $L^1$ bound for $g_T''$. The functions and their first derivatives vanish at infinity for each fixed $T$, so two integrations by parts give
$$
 |I_T(v)|\le C/(1+v^2),\qquad
 I_T(v)\longrightarrow
 \frac{1}{4\sqrt{2\pi\sigma^2}}\, e^{-v^2/(2\sigma^2)} . \tag{4}
$$

Now set $\xi_j=T\rho_j+\sqrt T\,v_j$ for $1\le j\le d$, and $v_0=-\sum_{j=1}^d v_j$, which automatically gives $\xi_0=T\rho_0+\sqrt T\,v_0$. Insert the shifted formulas into (2). The real exponential factors combine **exactly** to $e^T$ by $\sum\xi_j=T$ and $\sum\psi_{b_j}(i)=d$. The Jacobian on the independent coordinates is $T^{d/2}$. Thus
$$
 \sqrt T\,e^{-T}F_T(0)=
       \int_{\mathbb R^d}\prod_{j=0}^d I_{j,T}(v_j)\,dv_1\cdots dv_d ,
$$
and the same equality holds for $W_T$ with absolute values on the right. By (4) both integrands are dominated by $C\prod_{j=1}^d(1+v_j^2)^{-1}$, bounding the reference factor by a constant. The common limiting integrand is a strictly positive Gaussian. Its integral is $C_d\in(0,\infty)$, proving (3). In fact the integral equals $4^{-(d+1)}/\sqrt{2\pi\sum_{j=0}^d\sigma_j^2}$ by convolution of centered normal densities at zero.

## 5. Exact photon budgets

Fix $X$ large and put $T=X/L$, $h=T/N$. Sample
$$
 a_n=h^d B_T(hn),\quad n\in\mathbb Z^d,\qquad
 W_{T,N}=\sum_n |a_n|,\qquad A_{T,N}(x)=\sum_n a_n e^{ihn\cdot x}.
$$
By (2) each nonzero coefficient uses exactly the allowed occupations $n_1,\ldots,n_d$ with $N-\sum n_j$ photons in the reference arm. At fixed $T$ Riemann sums give $W_{T,N}\to W_T$ and $A_{T,N}(0)\to F_T(0)$.

The uniformity for all drift phases requires one more bound. Replace $B_T$ on each half-open cube of side $h$ centered at $hn$ by the constant value $B_T(hn)$. Since $B_T$ is continuous of compact support, the resulting step function converges in $L^1$ at fixed $T$. Integrating its inverse transform explicitly gives
$$
 \sup_{x\in\mathbb R^d}
 \left|F_T(x)-A_{T,N}(x)
     \prod_{j=1}^d\operatorname{sinc}(hx_j/2)\right|=o_N(1),
 \qquad\operatorname{sinc}(z)=\sin(z)/z,\quad\operatorname{sinc}(0)=1 .
$$
At $x=\theta/h$ with principal phase representatives every sinc factor is at least $2/\pi$. If $\|\theta\|_\infty\ge X/N=Lh$, (1) now gives $|A_{T,N}(x)|\le(\pi/2)^d(1/2+o_N(1))$.

Prepare a normalized superposition of the occupation states with coefficients $\sqrt{|a_n|/W_{T,N}}$, omitting zero coefficients. Project onto the normalized state with these coefficients multiplied by $e^{-i\arg a_n}$. The silent amplitude is $A_{T,N}(\theta/h)/W_{T,N}$. Both preparation and readout are phase-independent. By (3), for every fixed $p<1$ the limiting origin probability at fixed $T$ is greater than $p$ whenever $T$ is sufficiently large. Hence the strategy is admissible for all sufficiently large $N$ at each such $T$.

Taking $N\to\infty$ first gives
$$
 p e^{-2X/L}\le e_p(X)\le \frac{(\pi/2)^{2d}}{4W_T^2}
      =O_d(T e^{-2T}),\qquad T=X/L\to\infty.
$$
The left inequality applies even to adaptive strategies. The right inequality uses only a parallel probe, so both strategy classes give the asserted limit. All asymptotic estimates here keep $d$ fixed.

**Consequence for many arms.** With $\theta=du$ and $r=\pi/2-\theta$, stationarity gives $r=\arcsin(\sqrt d\sin(\theta/d))=\theta/\sqrt d+O(d^{-3/2})$. Thus $\theta=(\pi/2)/(1+1/\sqrt d)+O(d^{-3/2})$ and $L_d=(d+\sqrt d)/\theta+O(d^{-1/2})$. In particular
$$
 d\kappa_d=\pi(1-2/\sqrt d+3/d+O(d^{-3/2})).
$$

The proof is analytic. The local computations accompanying it are regression checks only.
