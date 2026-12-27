# A curvature measure and a weighted spectral test on log-radius graphs

PC-90962 · Local research supplement for [the resonance estimates](triples.md)

Let the area of a bounded convex planar section be $\pi$. Write $k=\sqrt\omega$, $d=P/(2\pi)-1$. Retain the cylinder coordinates and all notation of [the cubic proof](triples.md), in particular (T7)–(T13). Angular integration is normalized. The new argument also applies to sections with flat sides.

**Claim.** A nondisk satisfies $|Q_\Omega|<|Q_B|$ whenever any row applies.

| $k$ | Sufficient upper bound on $d$ |
|---|---|
| $[5.092,6]$ | 0.00175 |
| $[6,10]$ | 0.00190 |
| $[10,16]$ | 0.00205 |
| $[16,22]$ | 0.00210 |
| $[22,33.2]$ | 0.00205 |

As $5.092^2<26$ and $33.2^2>1100$, the existing global low and high bounds give the all-frequency condition $d\le0.00175$. By (OT2) a general section at $\omega\ge537$ with $k\le33.2$ is covered as well, since $537\cdot0.00205>1.1$. Thus the global high threshold is reduced to 537. These implications use the earlier local results, beyond the version in issue 9471.

## 1. From perimeter to slope

Use the Steiner origin and support function $H_s=1+d+\xi$, initially with zero first harmonic. Set $D=2d+d^2$, $\epsilon=d+\sqrt{3D/2}$, $M=1+\epsilon$, $m=1-\epsilon-4d$. As in §6 of the cubic proof, $\sum_{|j|\ge2}(j^2-1)|\xi_j|^2=D$, $\|\xi\|_\infty\le\sqrt{3D/2}$. For the initial radius $R$ one has $W=\langle(R-1)^2\rangle\le wd$, where
$$
 w=\frac{d+D/(3d)+2\epsilon}{1-\epsilon}.
$$
Since $H_s\ge R$, $\langle H_s-R\rangle=d+W/2$, and the linear term of $H_s-1$ has no first harmonic, the first coefficient of $\log R$ has modulus at most $cd$, where
$$
 c=\frac{1+w/2}{1-\epsilon}+\frac{d+D/(3d)}{2(1-\epsilon)^2}.
$$
Here we subtracted $\log H_s$, then used the Taylor remainder of $\log$ about one.

One can center $h=\log R_p$ with zero first harmonic by shifting the origin by $|p|\le6d$. Indeed put $e=(\cos\theta,\sin\theta)$, $\Phi(p)=\langle e\log R_p\rangle$. For a smooth section differentiate the radius at fixed direction, then integrate by parts to get
$$
 D\Phi(p)=\left\langle\frac{I-3ee^{\mathsf T}}{R_p}\right\rangle .
$$
In detail the radial derivative with respect to the origin gives $-(e-h'e^\perp)/R_p$ for the gradient of $h$. Now $h'/R_p=-(1/R_p)'$, giving the identity. On the stated ball $m\le R_p\le M+6d$. In particular $|\log R_p|\le-\log m$ and $|1/R_p-1|\le1/m-1$, since $m(M+6d)=(1+d)^2-(\sqrt{3D/2}+6d)^2<1$. Therefore $\|D\Phi+I/2\|\le\sqrt{11/8}(1/m-1)$ by the second moment of $1-3\cos^2\theta$. The checker verifies $c+6(1.174)(1/m-1)<3$, so $p+2\Phi(p)$ maps the ball to itself. Use its fixed point. For general convex sets one may pass from smooth strictly convex outer approximations with area renormalized to $\pi$, taking a limit of the centers. The inequalities ensuring the fixed point have strict margins.

At the Steiner origin the derivative of $H_s$ is bounded by $v$ if $v<0.50$ and
$$
 \frac{v^3}{6\pi M D}+1.37\frac{3v}{8\pi M}>1.
$$
Indeed use the triangle in §6 of the cubic proof of height $v$ if a larger absolute slope occurs. Its length is at most $0.50$, so $2\cos^2(0.25)-1/2>1.37$ suffices. After centering use
$$
 H=-\log m,\quad \delta=(v+6d)/m,\quad s_*^2=(4D/3+18d^2)/m^2.
$$
The bounds are $\|h\|_\infty\le H$, $\|h'\|_\infty\le\delta$, $\sigma=\|h'\|_2\le s_*$. To prove the last bound write $H_p$ for the shifted support, $y=H_p'/H_p$, $\alpha_0$ for normal angle. In the smooth strictly convex case $\theta=\alpha_0+\arctan y$ and $h'(\theta)=y$. The integral of $y^2 d(\arctan y)$ over a period is zero by the chain rule. Consequently
$$
 \sigma^2=\int y^2\,\frac{d\alpha_0}{2\pi}\le\frac{\langle(\xi')^2\rangle+|p|^2/2}{m^2}.
$$
Here $\langle(\xi')^2\rangle\le4D/3$. For the nonsmooth case use the same approximation and lower semicontinuity. All caps are evaluated at the upper endpoint of the allowed deficit. For smaller $d$ the same bounds apply by monotonicity, including the test at fixed $v$.

Write $g=h'$ and let $\rho$ bound half its essential oscillation. The checker chooses $\rho-\arctan\rho>\pi s_*^2$, sufficient by the two disjoint triangle bounds in the cubic proof. More generally if $a=\|g\|_\infty$, every continuous nonnegative $f$ satisfies
$$
 \langle f(|g|)\rangle\ge \frac1{2\pi}\int_0^a \frac{f(t)}{1+t^2}\,dt .
 \tag{R1}
$$
In the smooth case take the arc on which $g$ passes from zero to its positive maximum, or from its negative minimum to zero, choosing the larger extreme. Multiply $(\arctan g)'\le1$ by $f(|g|)$ and integrate using an antiderivative. No monotonicity is needed. For Lipschitz convex log graphs the polar-support smoothing of §4.2 in the cubic proof gives almost everywhere convergence of slopes along a subsequence, uniform boundedness and $\liminf a_j\ge a$. This proves (R1).

## 2. The main resonance cost

Here $g=h'$ and $\rho_g\le\rho$. The direct Fourier calculation
immediately before (T10) gives a cost at most $\rho R_j^*$ per
unit $\beta_j$ for the separated product. We use the slightly
larger nonnegative coefficient implemented in the spectral test,
$$
  (\rho+(1+\delta^2)/(2j))R_j^* .                                  \tag{R2}
$$
Thus the coarser allowance $2\rho R_j^*$ in (T10) may be
replaced by (R2). Positivity of $b_j$ is checked as in the cubic
proof. The slope estimate (R1) remains valid for nonsmooth graphs.

We further replace $2.32\sigma$ in (T10) by $s_*\sum_{|j|\ge2} c_{|j|}\beta_j$ where $c_n=2.25$ for $n\le3k_+$ and $1.85$ beyond, with $k_+$ the right cell endpoint. In (T9) use weights $c_i b_i,c_j b_j$. At outputs $n\le3k_+$ both weights use $2.25$, otherwise both factors are at least $1.85$. The corresponding squared sums before dividing by these factors are verified by [the grouped convolution test](verify_inner4_g.py) through $N=\lceil14 k_+\rceil$ and by the same analytic tail as in §5.2 of the cubic proof above $N$.

## 3. A weighted multiplication test

Set $\eta=1/2$, $p=P_\eta$ of (T11), $K$ the left endpoint, and
$$
 \begin{aligned}
 M(z,b)&=2H^2 e^{2H}\{1.67z^2+0.67b^2+(4p/\eta)(z^2+b^2)\},\\
 C&=3s_*^2+0.60s_*^2\{0.7+M(1.94,0.98)+0.6p(1.94)^2\}
                   +30(0.45)s_*^2/K,\\
 a_n&=1-C-s_*c_n-(\rho+(1+\delta^2)/(2n))R_n^*-M(Z_n,M_n),\\
 t_n&=p(Y_n^2+U_n^2)/a_n\quad(n\ge2),\qquad t_0=1/0.6.
 \end{aligned}
$$
Use $Y_n,U_n,Z_n,M_n$ as in (T12). The graph bounds have $H<0.11$ and $s_*<0.083$. For $f=h-h_0$, Cauchy–Schwarz gives $\|f\|_\infty\le \sqrt{\pi^2/3-2}\,s_*<0.11$. Thus §4 of the cubic proof gives $|h_0|\le e^{0.22}\sigma^2/4$ and $\beta_0\le e^{0.44}s_*^2/(4\cdot0.71)<0.60s_*^2$. With (R2) and the weighted convolution estimate it suffices to prove $a_n>0$ and
$$
 pG^2< \sum_{|j|\ge2}\beta_j a_{|j|}+0.6p(1.94)^2\beta_0 .
 \tag{R3}
$$
Indeed these are the costs in (T10), (T12) and §4. For clarity, they imply $G^2<1$ and $|\mathcal Z|/\mathcal B\le 2.75+1+1<5$ including the unsubtracted quartic cost. The last term of $C$ thus pays for $|A||\mathcal Z|^2/\mathcal B$ and strict amplitude comparison follows.

Let $m_1=g^2$. By the definition of $G$, it is the norm of multiplication by $g$ applied to a two-component field whose contributions at angular order $j$ have squared norms at most $\beta_j(Y_{|j|}^2+U_{|j|}^2)$, with the mean bounded by $1.94^2\beta_0$. A sufficient condition for (R3) is that multiplication by $g$ after the angular multiplier $\sqrt{t_{|j|}}$ have operator norm less than one on $L^2$ (set the first-harmonic multiplier to zero). Indeed divide each input mode by $\sqrt{t_{|j|}}$ before applying this operator. The squared norm of that input times $p$ is bounded by the right side of (R3). The scalar norm estimate applies componentwise and can be integrated in the radial variable.

Here is a finite rank criterion. Take $v\ge t_0$ dominating $t_n$ beyond a cutoff, with $v\delta^2<1$. Multiplying the operator by its adjoint gives an upper bound
$$
 v m_1 +\sum_{|j|\ge2} (t_{|j|}-v)_+
             |g e^{ij\theta}\rangle\langle g e^{ij\theta}| .
$$
Conjugate the sum by $(1-vm_1)^{-1/2}$ and bound its norm by the trace. This proves sufficiency of
$$
 2\,I(v)\sum_{n\ge2}(t_n-v)_+ < 1,\qquad
 I(v)=\frac{s_*^2-(\delta-\arctan\delta)/(2\pi)}{1-v\delta^2}
  +\frac{\operatorname{arctanh}(\sqrt v\,\delta)/\sqrt v-\arctan\delta}{2\pi(v+1)} .
 \tag{R4}
$$
In fact $\langle m_1/(1-vm_1)\rangle\le I(v)$. For the true absolute extreme $a$, apply (R1) to $t^2/(1-va^2)-t^2/(1-vt^2)$ on $[0,a]$, extending by zero. The resulting upper bound is the formula for $I$ with $\delta$ replaced by $a$. It increases up to $\delta$, since the derivative equals $2va(s_*^2-(a-\arctan a)/(2\pi))/(1-va^2)^2$. The last numerator is nonnegative by the checked $\delta-\arctan\delta<2\pi s_*^2$.

## 4. Mode profiles and the infinite tail

Use [the profile test](verify_inner4_profiles.py) on the grid of (T13) up to $k=33.2$, clipping the last cell to this endpoint. For each cell it produces [integer ceilings](inner4_profiles.json) on $1000(Y_n,U_n,Z_n,M_n,R_n^*)$ through $n=\lceil 4k_+\rceil$. The proof of the interval extension is the same as in §5.3 of the cubic note. For the increased cutoff the denominator and term 90 are still checked individually ($>0.99$ in modulus and $<10^{-42}$ respectively). The ratio beyond that term is below $0.034$, the absolute coefficient sum is at most $e^{33.2}$ and the highest degree at most 313. Thus the same additive $10^{-20}$ covers the normalized truncation errors, also for the first derivative and after division by the radial variable for positive powers. The precision here is 220 bits.

For the remaining modes let $u=k/n\le1/4$, $P=e^{-t} V_1$, $E=e^{-nt}$. We use the following estimates in addition to (T13).
$$
 |P'|\le1.12 k,\qquad |V_n-E|\le \frac{k^2 t}{2n}E,\qquad
 \|P'\|^2/k\le k\,\operatorname{Im}D_0/|D_0|^2=:Z_0 .
$$
The first and third follow from $P'=-s e^{-2t}V_0/D_0$, $s=ik^2$, and $|V_0|\le1$. For the second, apply the positive Dirichlet inverse of $-\partial_t^2+n^2$ on the half-line to a source bounded by $k^2 E$ using $|V_n|\le E$. Thus
$|P\bar V_n-E|\le(1.12+u/2)kt E$. It follows by integration that $\operatorname{Re}\int e^{-2t}P\bar V_n\,dt\ge0$ since $(1.12+u/2)k<n+2$.

Write $c_0\le\operatorname{Re}D_1/k\le c_1$ and $1/8<\operatorname{Im}D_1/k\le c_2$ using the checked enclosures. Put $B=(\operatorname{Re}\alpha)(1-c_1u)-|\operatorname{Im}\alpha|c_2u$ and $C_0=Z_0-2(c_0+1/k)$. Since $0\le\operatorname{Im}D_n\le k^2/(2n+2)$,
$$
 \begin{aligned}
 b_n/n&\ge B,\qquad R_n^*\le\{(1-c_0u+u^2/2)^2+c_2^2u^2\}/B,\\
 Z_n^2&\le(0.76+u/2)u/B,\qquad M_n\le(0.98/k)\sqrt{u/B},\\
 Y_n^2+U_n^2&\le
 \{1+u^2/2+C_0u+(2.24+u)u^3+4.48u^2/k\}/B.
 \end{aligned}
$$
Here the bound on $Z_n$ uses the positive cross integral above and $k\int e^{-2t}|P|^2\le\operatorname{Im}D_1/k$. For the last row, before division by $b_n$, integration of the derivative cross term gives
$$
 \operatorname{Re}D_n+\|P'\|^2-2\operatorname{Re}(1+D_1)
       +2\operatorname{Re}\int P''\bar V_n\,dt .
$$
Use $P''=ik^2 e^{-2t}P-2P'$. The real part from $ik^2 e^{-2t}E$ vanishes, so the previous error bound gives the term $(2.24+u)u^3$ after division by $n$, and $2P'$ gives the other term. The checker covers $u\in[0,1/4]$ by 50 closed intervals. The sign $C_0<0$ is checked before using its lower $u$ endpoint. Choose $v$ as the larger of 1.7 and the maximum of the upper bounds on the infinite tail of $t_n$.

## 5. Verification

From this directory with python-flint 0.9.0 and assertions enabled run

~~~sh
python -I -B verify_inner4_profiles.py
python -I -B verify_inner4_g.py
python -I -B verify_inner4.py
~~~

The profile step replaces the local integer table. The cubic step checks all 240 cells. The final step uses 230 of them, beginning at 5.092, verifies the graph bounds and all the positive denominators, and evaluates (R4). The [recorded output](verify_inner4-output.txt) gives the number of cells in each row and the largest left side in units of $10^{-5}$ with upward rounding. The five bounds are $0.84423$, $0.93156$, $0.95299$, $0.94769$, and $0.98145$.
