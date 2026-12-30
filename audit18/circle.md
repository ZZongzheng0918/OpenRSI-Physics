# A periodic construction and a finite-threshold rate

This research supplement to [the main construction](../phases18/solution.md) addresses [PC-91374](../problem.json). It uses the idea of an analytic factor on each arm and the covering pattern of [Yu's regular curve](https://github.com/hmyuuu/OP/blob/7d74cfafb819b0ac37b64019867faa3536e70d6c/proposals/op-0083-multiphase-drift-alarm-exponent/sources.md). Working directly on circles gives a uniform estimate for large photon budgets, including the regime of a small fixed drift angle. Throughout $d\ge1$ is fixed and $p\in(0,1)$ is the required silence probability at the origin. We allow arbitrary ancillas and phase-independent controls as in the problem. All logarithms are natural.

## 1. Result and parameters

Set
$$
 k_*=\tfrac14\tan(\pi/(4d)),\quad
 k=\tanh(\eta/2),\quad 0<k\le k_*,
$$
$$
 \delta(\eta)=\min_{0<u<\pi/(2d)}
 \left[2\arctan(k\tan(du))+2\arctan(k\cot u)\right].
$$
Write $\eta_*=2\operatorname{arctanh}(k_*)$. Let $T=N\eta$. There are constants $C_d<\infty$ and $T_{d,p}<\infty$ such that for every $0<\eta\le\eta_*$ and integer $N$ with $T\ge T_{d,p}$,
$$
 p e^{-2T}\ \le\ \varepsilon_p^{\rm all}(N,\delta(\eta))
 \le\ \varepsilon_p^{\rm parallel}(N,\delta(\eta))
 \le\ C_d T e^{-2T}. \tag{C1}
$$
The lower bound holds even without the restriction on $T$. In particular, for every fixed drift threshold $0<\delta\le\delta(\eta_*)$, the exact exponent per photon is $2\eta$ where $\delta=\delta(\eta)$. Also, for any sequence with $\delta\to0$ and $N\delta\to\infty$ the exponent normalized by $N\delta$ tends to $2/L_d$.

To see the parameter facts, the objective extends to both endpoints of the $u$-interval with value $\pi$. At $u=\pi/(4d)$ its value is at most $4\arctan(1/4)<\pi/2$. The derivative divided by $2k$ is
$$
 \frac{d}{\cos^2(du)+k^2\sin^2(du)}
  -\frac{1}{\sin^2 u+k^2\cos^2 u}.
$$
This is strictly increasing, and the unique minimizer $u_\eta$ solves
$$
 \cos^2(du_\eta)-d\sin^2 u_\eta=(d-1)k^2/(1-k^2).
$$
In particular $u_\eta$ extends continuously to the unique interior solution at $k=0$, the minimizer in the definition of $L_d$. The implicit function theorem at that solution gives $u_\eta=u_0+O_d(k^2)$. Both objective terms increase strictly with $k$ at every interior $u$. Evaluating at the minimizer of the larger parameter shows that $\delta(\eta)$ increases strictly. It is continuous and satisfies
$$
 \delta(\eta)=\eta L_d+O_d(\eta^3). \tag{C2}
$$
Define the angle half-widths $c_0=2\arctan(k\tan(du_\eta))$ and $c_j=2\arctan(k\cot u_\eta)$ for $1\le j\le d$. Each $c_j/\eta$ has positive finite limit. In particular these ratios lie in a fixed compact subinterval of $(0,\infty)$ throughout the allowed range.

## 2. A curve on the unit circle

As in [the main proof, §1](../phases18/solution.md), purifying an arbitrary strategy gives the silence probability as the squared norm of a vector polynomial $G$ in $e^{i\theta_j}$, of total degree at most $N$. Homogenize every monomial to degree $N$ by adjoining powers of the reference variable. Call the resulting polynomial $G_{\rm hom}$. For unimodular arguments $z_j$ the common factor $z_0^N$ has no effect on the norm, and the phases tested are $\arg(z_j/z_0)$.

Put $r=e^{-\eta}$ and $D(z)=(r+z)/(1+rz)$. For $t_j=(j-1)\pi/d$ consider the disk map with components
$$
 z_0=D(z^d),\qquad z_j=D(-e^{-2it_j}z)\quad(1\le j\le d).
$$
Each component has value $r$ at zero and is unimodular on the unit circle. With $z=e^{2it}$ take the nearest $t_j$ modulo $\pi$, writing $v=t-t_j$ reduced modulo $\pi$. Then $|v|\le\pi/(2d)$. The identity $D(e^{2iv})=(1+ik\tan v)/(1-ik\tan v)$ shows that the angular separation of $z_0$ and $z_j$ before folding into the principal range is
$$
 B=2\arctan(k\tan(d|v|))+2\arctan(k\cot |v|)
$$
by continuity at the endpoints too. Thus $B\ge\delta(\eta)$. For $|v|\le\pi/(4d)$ the first term is at most $2\arctan(1/4)$, while for $|v|\ge\pi/(4d)$ the second is bounded by the same number. So $2\pi-B\ge\pi/2>\delta(\eta)$ as well. Some phase is therefore in the drift region on every boundary point. The norm at zero of the analytic vector obtained by composing $G_{\rm hom}$ with the map is at least $r^N\sqrt p$. Its boundary norm is at most the square root of the worst miss probability. The maximum principle proves the lower bound.

## 3. Positive frequencies on the circle

Work in $w$ with period $2\pi/\eta$, so a phase shift $\theta$ corresponds to $w\mapsto w+\theta/\eta$. Write $I=[-\pi/\eta,\pi/\eta]$. In the upper half-plane define
$$
 \psi_j(w)=\frac{1}{i\pi}\log
 \frac{\sin((\eta w-c_j)/2)}{\sin((\eta w+c_j)/2)}.
$$
The ratio is $(Z-\tan(c_j/2))/(Z+\tan(c_j/2))$ with $Z=\tan(\eta w/2)$ in the upper half-plane. Take argument in $(0,\pi)$. Consequently $\psi_j$ is periodic and $0<\Re\psi_j<1$. At a real non-endpoint its boundary real part is the indicator of $|\eta w|_{\mathbb T}<c_j$. At height one,
$$
 \psi_j(i)=\frac{2}{\pi}\arctan(\tan(c_j/2)/k),\qquad
 \sum_{j=0}^d\psi_j(i)=d.
$$
Moreover $\psi_j'(i)=i\beta_j$, $\psi_j''(i)=-\gamma_j$ with
$$
 \beta_j=\frac{\eta\sin c_j}{\pi(\cosh\eta-\cos c_j)},\qquad
 \gamma_j=\frac{\eta^2\sin c_j\sinh\eta}{\pi(\cosh\eta-\cos c_j)^2}.
$$
All have positive finite limits as $\eta\downarrow0$. Use $\lambda=(\sum_j\beta_j)^{-1}$ and $\rho_j=\lambda\beta_j$, so $\sum_j\rho_j=1$. Define
$$
 R(w)=\frac{\eta^2}{(1-e^{-\eta}e^{i\eta w})^2},\qquad
 f_j(w)=R(w)\exp(\lambda T\psi_j(w)),\qquad
 a_{j,m}=\frac{\eta}{2\pi}\int_I f_j(t)e^{-im\eta t}\,dt .
$$
Each $f_j$ is bounded on the upper half-plane at fixed parameters. Shifting the contour to height $y>0$ keeps the integral unchanged by periodicity, first shifting between strictly positive heights and taking the lower height to zero by bounded convergence. For $m<0$ let $y\to\infty$ to obtain $a_{j,m}=0$.

For all occupations $m=(m_0,\dots,m_d)$ with $m_j\ge0$, $\sum_j m_j=N$, let
$$
 b_m=e^{-d\lambda T}\prod_{j=0}^d a_{j,m_j},\quad
 W=\sum_m|b_m|,\quad
 F(\theta)=\sum_m b_m e^{i\sum_j m_j\theta_j},\quad \theta_0=0.
$$
This polynomial is exactly
$$
 F(\theta)=e^{-d\lambda T}\frac{\eta}{2\pi}
    \int_I e^{-iN\eta t}\prod_{j=0}^d f_j(t+\theta_j/\eta)\,dt.
$$
Indeed take the coefficient of degree $N$ on a horizontal line of positive height, where the Fourier series converge absolutely, and use the same contour shift. If $|\theta_j|_{\mathbb T}\ge\delta(\eta)=c_0+c_j$ for some $j$, the open boundary arcs for that signal and the reference are disjoint. Hence at most $d$ real parts are one almost everywhere along the line of height zero.

For $y=0,1$ and $t\in I$,
$$
 |1-e^{-(1+y)\eta}e^{i\eta t}|^2
 =(1-e^{-(1+y)\eta})^2+4e^{-(1+y)\eta}\sin^2(\eta t/2)
 \ge c\,\eta^2(1+t^2)
$$
with $c>0$ depending only on $d$. Thus $|R(t+iy)|\le C/(1+t^2)$. Use this decay on the reference and boundedness on the other arms to obtain
$$
 \sup_{\|\theta\|_{\mathbb T,\infty}\ge\delta(\eta)}|F(\theta)|\le C_d \eta. \tag{C3}
$$

## 4. Weight normalization uniformly in the period

At height one, set
$$
 g_j(s)=R(i+s/\sqrt T)\exp\left(\lambda T
 [\psi_j(i+s/\sqrt T)-\psi_j(i)-i\beta_j s/\sqrt T]\right),\qquad
 I_j(v)=\frac1{2\pi}\int_{\sqrt T I}g_j(s)e^{-ivs}\,ds .
$$
For $v=(\eta m-T\rho_j)/\sqrt T$ the shifted formula is
$$
 a_{j,m}=\frac{\eta}{\sqrt T}
 e^{\eta m+\lambda T\psi_j(i)}I_j(v).
$$
Write $\sigma_j^2=\lambda\gamma_j$. We claim, uniformly over $0<\eta\le\eta_*$ as $T\to\infty$,
$$
 \sup_{v\in\mathbb R}
 \left| I_j(v)-\frac{R(i)}{\sqrt{2\pi\sigma_j^2}}
                    e^{-v^2/(2\sigma_j^2)}\right|\to0,\qquad
 |I_j(v)|\le C_d/(1+v^2)\quad\text{on the shifted lattice}. \tag{C4}
$$

Here are the uniformity details. The derivatives of $\psi_j$ up to order three on the line of height one are uniformly bounded. For example its real part is bounded by one on every disk of radius $1/2$ there, and the positive Fourier coefficients of the real part on the boundary of the disk give the Taylor coefficients of orders at least one, up to the factor two and the radius powers. On $0<t<\pi/\eta$, $\Re\psi_j(i+t)$ strictly decreases, as follows by differentiation of the sine ratio. Its derivative equals
$$
 -\frac{\eta \sin c_j\,\sin(\eta t)\sinh\eta}
 {\pi|\cos c_j-\cos(\eta(t+i))|^2}.
$$
The function is even. Since $\gamma_j$ is uniformly positive, the exponent of $g_j$ has real part at most $-c s^2$ on $|s|\le r_0\sqrt T$ for some fixed small $r_0>0$, and at most $-c' T$ on the rest of the period. The first two derivatives of $R(i+t)$ in $t$ are bounded by $C/(1+t^2)$ using the denominator estimate above. On the central interval the first two $s$ derivatives of the exponent are $O(|s|)$ and $O(1)$ respectively. Elsewhere the corresponding bounds are $O(\sqrt T)$ and $O(1)$. It follows that $|g_j|+|g_j''|$ is bounded by $C(1+s^2)e^{-cs^2}$ on the central interval and by $C(1+T)e^{-c'T}/(1+s^2/T)$ elsewhere. The second bound has integral $o(1)$ even over the full real line. Taylor expansion on every bounded $s$ interval now gives uniform $L^1$ convergence to $R(i)e^{-\sigma_j^2 s^2/2}$ with the parameters evaluated at the current $\eta$, extending by zero outside the period. This gives the first part of (C4).

For the second part, at the specified lattice values of $v$ the product $g_j(s)e^{-ivs}$ is periodic of period $2\pi\sqrt T/\eta$, since the two linear phases combine to $-im\eta s/\sqrt T$. Its derivative is periodic too. Consequently both boundary terms vanish in two integrations by parts, including the one from $g'_j(s)e^{-ivs}$. The integral bound on $g_j''$ proves (C4).

With $a=\eta/\sqrt T$, the independent variables $v_j$ for $1\le j\le d$ lie on shifted lattices of spacing $a$, and $v_0=-\sum_{j\ge1}v_j$. The reference variable is automatically a lattice point of the correct shift since $T=N\eta$. The sum can be extended to all $m_1,\ldots,m_d\in\mathbb Z$ since any negative occupation gives a zero coefficient. The prefactors combine to give
$$
 a^{-1}e^{-T}F(0)=a^d\sum_{v}\prod_{j=0}^d I_j(v_j),
 \qquad a^{-1}e^{-T}W=a^d\sum_{v}\prod_{j=0}^d |I_j(v_j)|.
$$
The first and second sums on the right differ by $o(1)$ and both equal
$$
 \frac{R(i)^{d+1}}{\sqrt{2\pi\sum_{j=0}^d\sigma_j^2}}+o(1).
$$
Indeed on a fixed cube (C4) gives uniform approximation by the same positive Gaussian product. Its Riemann sums tend uniformly to its integral since its parameters range over a compact subset of the positive reals, the shifts are arbitrary and $a\to0$. Its integral is the density at zero of a sum of independent centered Gaussian variables times $R(i)^{d+1}$. Outside the cube the reference factor is bounded and the remaining product is bounded by $C\prod_{j=1}^d(1+v_j^2)^{-1}$. The one-dimensional scaled sum of such tails beyond $B\ge2$ is $O(1/B)$ uniformly in all shifts and $a\le1$, by comparison with the integral. The main term stays bounded below by a positive constant, including as $\eta\downarrow0$ where $R(i)\to1/4$.

## 5. Physical probe and consequences

Prepare amplitudes $\sqrt{|b_m|/W}$ on the occupation basis and project onto amplitudes $\sqrt{|b_m|/W}e^{-i\arg b_m}$ on the same support. These operations are phase-independent. The silent probability is $|F(\theta)/W|^2$. The result at zero tends uniformly to one, so every fixed $p<1$ is admissible for large $T$. At drift, (C3) and the estimate on $W$ give the upper bound in (C1).

For a fixed sufficiently small drift angle this proves
$$
 \lim_{N\to\infty}-\tfrac1N\log\varepsilon_p(N,\delta)=2\eta(\delta).
$$
For the simultaneous regime, (C1)–(C2) give an error $O_{d,p}(\delta^2+\log(N\delta)/(N\delta))$ in the normalized exponent relative to $2/L_d$. For the iterated limit in the problem, existence of the inner limit at fixed $X=N\delta$ uses [the replication proof](../phases18/solution.md). In that proof the independent Dirichlet filters also admit a single symmetric occupation encoding, since one can use $qn_j+r_j$ photons in arm $j$ where $0\le r_j<q$. Quotient and remainder recover the base occupations and the filter labels. The unused budget goes into the reference. This is an isometry and reproduces the joint phases. Applying (C1) for fixed sufficiently large $X$ and then sending $X\to\infty$ gives the stated $2/L_d$ again.
