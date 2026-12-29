# The sign, signed area and first harmonic of a pure half-stroke

Use the conditions of [phase.md](phase.md), in particular the vanishing lifted half-turn, the half-motion $((x_h,0),I)$ with $|x_h|=1/200$, and the bounds on angles. All integrals here are on the half-period $[0,\tau]$, $\tau=\pi/4$. Write $J_h=J/2$, $z=(s,d)$, $v=\dot z$, and set
$$
 a=0.28583,\quad b=0.05293,\quad k=8a,\quad l=8b,
 \qquad \Gamma=\int s\dot d,\qquad
 E=\int\big((s+b\dot d)^2+(d-a\dot s)^2\big).
$$
Decimals in the inequalities are exact rationals.

**Necessary bounds.** The half-stroke has $x_h=-1/200$. It admits an expansion
$$
 s=\bar s+S\cos(8t+\phi)+e_s,\qquad
 d=\bar d-kS\sin(8t+\phi)+e_d .
$$
Both errors have mean zero. With $\rho=\sqrt{E/\tau}$,
$$
 |\bar z|\le\rho,\qquad
 \|e_s\|_\infty<0.86\rho,\quad
 \|e_d\|_\infty<3.29\rho .
$$
The differences $e_i(t)-e_i(t+\tau/2)$ are bounded by $1.00\rho$ and $3.78\rho$, respectively. The following two rows use distinct upper bounds on the **full** cost. The second row can be used whenever the tighter cost bound is independently available.

| Cost below | $\rho$ below | $-\Gamma$ between | $S$ between | $\lvert s\rvert$ below | $\lvert d\rvert$ below |
|---|---:|---|---|---:|---:|
| 0.02763 | 0.03083 | 0.03436 and 0.04606 | 0.060 and 0.0815 | 0.125 | 0.294 |
| 0.026935 | 0.0166 | 0.03629 and 0.04490 | 0.0685 and 0.0795 | 0.104 | 0.240 |

## Four pointwise inequalities integrated around the stroke

We prove
$$
 J_h-3x_h\ge0,\quad
 J_h+2.663x_h\ge0.67E,\quad
 J_h+4x_h-0.18\Gamma\ge0,\quad
 J_h+0.30\Gamma\ge0. \tag{1}
$$
The first immediately excludes positive translation and the second yields $E\le(J_h-0.013315)/0.67$.

Here are details for reproducing the rational certificate in [pure_check.py](pure_check.py). For each tuple $(\lambda,c,m)$ in the table below we show that the integrand of $J_h+\lambda x_h-m\Gamma-cE$, after subtracting a total derivative, is nonnegative. Use the half-angle tangents $p,q$ as in [endpoint.md](endpoint.md). Put $U=p+q,V=p-q$, $D_0=\mathrm{diag}(1/3,5/81)$, $\kappa=34/25$, $L$ and $D$ as in [proof.md](proof.md). The potential to differentiate is
$$
 z^T D_0z/\kappa+\psi,\qquad
 \psi=P_4-m(27/32)UV
  +\cos\theta\, [(-4/9+(10/81)(27/32))\lambda UV]
  +\sin\theta\, [\lambda U/3+P_3]+2(1-\cos\theta)P_2.
$$
In each coefficient list for $P_n$ the entry with zero-based index $i$ multiplies $U^i V^{n-i}/10000$. The endpoint values of the potential agree by shape and heading closure.

| $(\lambda,c,m)$ | $P_4$ | $P_3$ | $P_2$ |
|---|---|---|---|
| $(-3,0,0)$ | 582,−2018,531,−4213,787 | −108,4653,0,1387 | 249,429,0 |
| $(2.663,.67,0)$ | 263,3476,821,4578,440 | 12,−4685,−25,−1419 | −44,−247,−109 |
| $(4,0,.18)$ | 155,6730,574,8918,288 | 20,−8039,−186,−2468 | 111,−382,160 |
| $(0,0,-.30)$ | 214,−683,711,−374,−172 | 0,0,0,0 | 0,0,0 |

Let $A_x,A_y,A_\theta$ be the physical connection rows in $s,d$ coordinates, taken here as column vectors. Let $e_1,e_2$ denote the standard coordinate vectors. Define
$$
\begin{aligned}
 C&=(DL-D_0)/\kappa+c\begin{pmatrix}0&a\\-b&0\end{pmatrix}
       -(m/2)e_2 e_1^T,\\
 B_0&=D^2/\kappa-c\,\mathrm{diag}(a^2,b^2),\\
 h&=\tfrac12[\lambda(\cos\theta\,A_x-\sin\theta\,A_y)
                -\nabla_z\psi-A_\theta\partial_\theta\psi].
\end{aligned}
$$
The integrand after subtraction is exactly
$$
 (1-c)|z|^2+2v^T(Cz+h)+v^T B_0v .
$$
For polynomial arithmetic replace $\arctan t$ by $t-t^3/3+t^5/5-t^7/7$ in $z=(\arctan p+\arctan q,\arctan p-\arctan q)$ only, writing $\hat z$ for the result. For $\epsilon=1/80000$, $|z-\hat z|\le\epsilon|\hat z|$ since $(0.31)^8/[9(1-0.31^2/3)]<\epsilon$ and the linear coordinate change is a scaled isometry. The integrand is bounded below by
$$
 (1-c-3\epsilon)|\hat z|^2+
  2v^T(C\hat z+h)+v^TBv,\qquad B=B_0-\epsilon CC^T .
$$
This follows by Young's inequality applied to $2v^TC(z-\hat z)$.

The verifier checks $B\succ0$ via both leading minors, and, putting $g=C\hat z+h$, checks
$$
 \left[(1-c-3\epsilon)|\hat z|^2-\gamma(5\hat s^2+\hat d^2)^2\right]\det B
 -g^T\operatorname{adj}(B)g\ge0,
$$
with $\gamma=0.02$ for the second row and zero otherwise. This suffices by minimization in $v$. It even retains the additional quartic term on the right of the second inequality of (1).

Use the common positive denominator of $D$ from the cost proof, multiplying the connection numerators of [endpoint_check.py](endpoint_check.py) by $3/2$ to use that denominator. The program tests this denominator relation exactly. Write $t=\tan(\theta/2)$, so $|t|<0.355$. Clear $(1+t^2)^2$ and the fourth power of the positive denominator. The polynomial has total degree at most 60 in $p,q$ and degree at most four in $t$.

The substitution $(p,q)=(0.31r,\pm0.31rw)$ and its interchange suffice for $0\le r,w\le1$, taking $t=\pm0.355u$, $0\le u\le1$. Indeed simultaneous negation of $p,q,t$ preserves the polynomial by reflection. Divide out $r^2$, checking exact divisibility. A box is discarded only if $31r(1+w)>31$ throughout for equal signs or $31r(1+w)>55$ throughout for opposite signs. These exclusions follow from $|p+q|\le0.28(1-pq)$ and $|p-q|\le0.55(1+pq)$ in [phase.md](phase.md). For all other boxes verify positive Bernstein coefficients in all three variables, subdividing by midpoint de Casteljau in cyclic order. The power-to-Bernstein coefficient at index $j$ for power $i\le j$ in degree $n$ is $\binom{j}{i}/\binom{n}{i}$. Only positive factors are used to clear denominators. See [the check output](pure_results.txt).

## Fourier estimates including the entire tail

Use the convention $\operatorname{Re}(A_n e^{8int})$ for the positive-frequency term of a real signal. Write $u=s+b\dot d$, $w=d-a\dot s$. For the $n$-th coefficients
$$
 u_n=s_n+inl d_n,\qquad w_n=d_n-ink s_n .
$$
At $n=1$ use the decomposition diagonalizing the signed area. Set
$$
 c_1=Se^{i\phi}=\tfrac12(s_1-i d_1/k),\qquad w_1=d_1-ik s_1 .
$$
Then
$$
 s_1=c_1+iw_1/(2k),\qquad d_1=ikc_1+w_1/2 .
$$
In particular
$$
 \operatorname{Im}(\overline{s_1}d_1)=k S^2-\frac{|w_1|^2}{4k},\qquad
 |s_1|^2+|d_1|^2=(1+k^2)S^2+\frac{1+1/k^2}{4}|w_1|^2+
 (k-1/k)\operatorname{Im}(\overline{c_1}w_1). \tag{2}
$$
These are different quadratic forms. The cross term in the second identity must be retained in the [energy estimate](pure_el.md). [pure_modes.py](pure_modes.py) checks both identities and reconstruction on the determining grid $\{-1,0,1\}^4$ of the real and imaginary parts of $s_1,d_1$. Both sides have degree at most two in each variable.

For $n\ge2$ invert the system with determinant $1-n^2kl$. By Cauchy–Schwarz and Parseval the squared error bounds excluding the means, in units of $\rho^2$, are
$$
 \frac1{2k^2}+2\sum_{n\ge2}\frac{1+n^2l^2}{(1-n^2kl)^2}<.86^2<.74,\qquad
 \frac12+2\sum_{n\ge2}\frac{1+n^2k^2}{(1-n^2kl)^2}<10.8.
$$
Here a real harmonic of complex amplitude $A$ has mean square $|A|^2/2$. For opposite times retain only odd indices and multiply by four. Including the mean adds one to the corresponding squared bound. The tail after $N=400$ for slope $h=l$ or $k$ is at most $2(h^2+N^{-2})/[N(kl-N^{-2})^2]$, by summing $1/n^2$ using its integral. The script checks these bounds by exact rational arithmetic. The case $E=0$ would force both components to vanish since $1/2<kl<1$, contrary to the target.

The first frequency contributes $\pi\operatorname{Im}(\overline{s_1}d_1)$ to $-\Gamma$. Its negative correction in (2) costs at most $2/k$ times the energy of that frequency because $E_1\ge\tau|w_1|^2/2$. For $n\ge2$ the contribution to $-\Gamma$ is at most
$$
 \frac{8n}{2(\sqrt{(1+n^2k^2)(1+n^2l^2)}-n(k+l))}
$$
times that frequency's contribution to $E$, by the arithmetic-geometric mean inequality on the two squared amplitudes. This factor decreases for $n\ge2$ since $n^{-2}+(kl)^2 n^2$ increases there. Its value at two is below $11.2$. In the reverse direction use $E_n\ge2(a+b)\Gamma_n$ separately on those modes. As $\max\{2/k,1/(2(a+b))\}<1.5$, adding the disjoint energy contributions gives
$$
 \pi k S^2-1.5E\le-\Gamma\le\pi k S^2+11.2E .\tag{3}
$$

First use only (1), hence $E\le(J_h-.013315)/.67$, to derive the two area and $S$ ranges in the table. For example the tighter row uses
$(.02-.026935/2)/.18\le-\Gamma\le .026935/.60$ and (3).

## First improvement using the retained quartic

For $Q_q(z)=qs^2+d^2$, $1\le q\le5.4$, and half-period average $\langle\cdot\rangle$, Parseval and weighted Cauchy–Schwarz applied to $2c_1=s_1-i d_1/k$ give
$$
 \langle Q_q(z)\rangle\ge (q|s_1|^2+|d_1|^2)/2
 \ge 2q k^2 S^2/(q+k^2) .
$$
Moreover $\sqrt{Q_q(z)}\le(1+\sqrt q\,\epsilon)\sqrt{Q_q(\hat z)}$ by the arctangent bound. Jensen's inequality therefore gives
$$
 \langle Q_q(\hat z)^2\rangle\ge
 .9998\,[2q k^2 S^2/(q+k^2)]^2 . \tag{4}
$$
For $q=5$ use the retained coefficient $.02$ in the second polynomial proof of (1). It implies
$$
 .67\rho^2\le (J_h-.013315)/\tau
 -.02\cdot.9998[10 k^2 S^2/(5+k^2)]^2 .
$$
Use the already obtained lower bounds for $S$. This proves the displayed $\rho$ bounds, in particular $\rho<.0166$ in the tighter row. Finally use $|s|\le S+\sqrt{1.74}\rho$ and $|d|\le kS+\sqrt{11.8}\rho$. The [mode output](modes_results.txt) includes both stages. The tighter row now gives access to the [second calibration](trial_energy_rho.md).
