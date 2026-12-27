# A contact argument for the oscillatory pipe inequality

Zongzheng Zhang, Tsinghua University · Computer-assisted proof for review, 27 December 2026

This is a computer-assisted proof for the convex class in [PC-90962](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605). The domain is an arbitrary bounded open convex subset of the plane of area $\pi$. For $\omega\ge0$ let $u$ be the weak Dirichlet solution of
$$
 (-\Delta+i\omega)u=1,\qquad q_\Omega=\pi^{-1}\int_\Omega u.
$$
Use $B$ for the unit disk. Boundary regularity beyond convexity is never assumed. The proofs referenced below are part of the argument. The computational certificates check explicit inequalities in those proofs.

**Claim.** For a nondisk and every finite $\omega\ge0$,
$$
                       |q_\Omega|<|q_B|.
$$
Translations of the disk give all equality cases. Conjugation supplies negative real frequencies if desired.

## 1. What remains after the outer and inner comparisons

Put $k=\sqrt\omega$, $r=P(\Omega)/(2\pi)=1+d$. We use the following results for general convex sections.

1. The [four-direction comparison](mixed3.md) proves strict comparison for $\omega\le26$. Its inputs are the successive comparisons through $29/4$, 10, 14, 17 and 22 in [conformal](conformal.md), [coupling](coupling.md), [inverse](inverse.md), [mixedband](mixedband.md) and [mixed2](mixed2.md).
2. The [real-shift and heat comparison](outer4.md) proves strict comparison for $k\ge22$. This uses the earlier [cubic proof](triples.md), its [cylinder coordinates](shear-source.md), and the [two-time bounds](outer3.md). In particular a competitor with $22\le k\le25.5$ would have $d<0.465/22^2<0.001$, and one with $25.5\le k\le33.5$ would have $d<0.575/25.5^2<0.001$. Both are excluded by the cubic proof, which also treats $\omega\ge1100$.
3. If $16\le k\le21$, a competitor must have $d<0.51/16^2<0.00210$. For $21\le k\le22$ it must have $d<0.465/21^2<0.00210$. The [curvature measure estimate](inner4.md) excludes both. Only its row $[16,22]$ is needed here.
4. At a contact $|q_\Omega|=|q_B|$, [outer4](outer4.md) gives
$$
 |\theta_B-\theta_\Omega|<0.034,\qquad k^2d<D,\qquad
 \theta_U=-\arg q_U .
$$
We use the following original bounds from that note, regardless of further improvements.

| $k$ | $D$ | $k$ | $D$ |
|---|---:|---|---:|
| $[5.09,5.14]$ | .90 | $[5.14,5.30]$ | .87 |
| $[5.30,5.40]$ | .84 | $[5.40,5.50]$ | .81 |
| $[5.50,5.65]$ | .78 | $[5.65,5.85]$ | .75 |
| $[5.85,5.925]$ | .72 | $[5.925,6.05]$ | .69 |
| $[6.05,6.60]$ | .66 | $[6.60,9.40]$ | .68 |
| $[9.40,10]$ | .71 | $[10,12]$ | .68 |
| $[12,16]$ | .57 | | |

All of these inputs precede the argument below. In particular they use no comparison established by this note.

For a fixed nondisk, if strict comparison fails, continuity from zero gives a contact with $5.099<\sqrt{26}<k<16$. Fix the closed frequency cell $[A,B_1]$ in $\omega$ containing it, as specified in §6. Take the two fixed angles
$$
 \theta_\pm=\theta_B((A+B_1)/2)\ \pm
                     \left(0.018+\frac{B_1-A}{2A}\right).
$$
The spectral expansion gives $|q'_B|\le-\operatorname{Im}q_B/\omega$, hence $|\theta'_B|\le1/\omega$. Thus the two angles strictly bracket $(\theta_B+\theta_\Omega)/2$. Their separation is less than $\pi$. The proof below gives
$$
 D_\theta=\operatorname{Re}\{e^{i\theta}(q_B-q_\Omega)\}>0
                         \quad(\theta=\theta_-,\theta_+).
 \tag{1}
$$
A positive linear combination of the two unit vectors gives the intermediate direction. Its projection must vanish at equal moduli. This contradiction proves the claim and covers any possible maximizer with straight sides, without moving a junction.

## 2. A family of constraints on the conformal mass

As in [the conformal proof](conformal.md), center the Riemann map at a point of maximum conformal radius and fix its phase. In disk coordinates write
$$
 F(z)=a_0+az+\sum_{n\ge3}a_nz^n,\quad
 a>0,\quad p_n=n|a_n|^2,\quad\mu=1-a^2=\sum_{n\ge3}p_n>0.
$$
The quadratic coefficient vanishes by stationarity. If $\mu=0$ the map is affine and the section a disk. With $f=\sqrt{F'}$ one has $f_0=\sqrt a$, $f_1=0$, $\sum_{j\ge2}|f_j|^2=r-a$ by convex exhaustion. The coefficient variance identity of [inverse, §2](inverse.md) with $X=|f_2|^2$ gives
$$
 r^2-1\ge a(r-a)-aX/3,\qquad r^2-1\ge2a(r-a)/3+X^2/2 .
$$
In the cell put $d_0=D/A$, $r_0=1+d_0$, $u_0=4.08d_0$. We have $r<r_0<1.04$ and $a>0.91543$ by [mixedband, §1](mixedband.md). In fact $\mu<u_0<0.15$. Otherwise $0.91543\le a\le\sqrt{1-u_0}$. Use the first inequality for $X\le2.69d_0$ and the second for $X\ge2.69d_0$. After replacing $X$ by this cutoff the differences of the right sides from $r^2-1$ decrease in $r$ and are concave in $a$. The verifier checks strict positivity at $r=r_0$ and both ends in $a$.

Here is an additional constraint, useful precisely when the second harmonic has to carry much of the mass. For any $z_*>0$,
$$
 \sum_{n\ge3}\frac{n p_n}{4a+(n-4)_+ z_*}
                  \le (r-a)+(r-a)^2/z_* .                         \tag{2}
$$
Indeed $na_n=2\sqrt a\, f_{n-1}+\sum_{j=2}^{n-3} f_j f_{n-1-j}$. Weighted Cauchy–Schwarz with squared weights $4a,z_*,\ldots,z_*$ gives the summand bound $|f_{n-1}|^2+\sum_{j=2}^{n-3}|f_j f_{n-1-j}|^2/z_*$. Sum and use Parseval. In a mass cell $0<u\le\mu\le v$ set
$$
 f_n^*=\frac{n}{4\sqrt{1-u}+(n-4)_+ z_*}
  -\left(\frac1{1+\sqrt{1-v}}+\frac{d_0}{u}\right)
     \left(1+\frac{r_0-\sqrt{1-v}}{z_*}\right).
$$
Then $\sum f_n^*p_n\le0$ by (2) and $(1-a)/\mu=1/(1+a)$. For $z_*\le0.9$ the sequence is nondecreasing. Therefore the value at $N+1$ suffices for all higher degrees. We shall use (2) twice, to shift the diagonal and to redistribute the costs of products. On a cell containing zero both changes are omitted.


## 3. The projected resolvent inequality and a short recursion

Use $t=|z|^2$, angular mean $\langle\cdot\rangle$, disk average $[\cdot]$ and the notation
$$
 \begin{gathered}
 g=F'/a-1=\sum_{n\ge3}x_n z^{n-1},\quad x_n=na_n/a,\quad
 S=g/(1+g),\quad T=gS=\sum_{j\ge5} y_j z^{j-1},\\
 V_0(t)=I_0(\sqrt{i\omega t})/I_0(\sqrt{i\omega}),\qquad
 W+iV=e^{i\theta/2}V_0(t).
 \end{gathered}
$$
The convex mapping criterion gives $|S(z)|\le |z|^2$ by [inverse, §3](inverse.md). For the rest of the proof the letter $d$ in a radial function denotes a real polynomial, distinct from the perimeter excess. Take real $d(t),c(t)$ vanishing at one and let $\psi=d(t)\operatorname{Re} S+\mu c(t)$. The projected resolvent inequality (I5) uses a real trial for the imaginary part. With $\rho=|F'|^2$, $H=\rho-1$, the cost of the second resolvent term is bounded by
$$
 [ (WH+\omega\rho\psi)(-\Delta_B)^{-1}(WH+\omega\rho\psi)]
                -2[VH\psi]+[|\nabla\psi|^2].
$$
This follows by completing squares in the real and imaginary parts in the Dirichlet norm. The equality $\rho\operatorname{Re} S=\rho-a\operatorname{Re}F'$ makes the source quadratic in the unbounded function $g$.

We give all the scalar quantities needed to implement the test. Let
$$
 \begin{gathered}
 X=W+\omega(d/2+\mu c),\qquad Y=W+\omega(d+\mu c),\qquad Z=W-\omega(1-\mu)c,\\
 {\cal K}_{ijL}(f,h)
 =\tfrac14\int_0^1 t^{L-1}
    \left(\int_0^1 u^{i-1}f(tu)du\right)
    \left(\int_0^1 v^{j-1}h(tv)dv\right)dt .
 \end{gathered}
$$
Here $X,Y,Z$ are the weights $W_1,W_2,W_0$ of [mixed2, §2](mixed2.md). Unless specified otherwise all radial integrals use $dt$ over $[0,1]$. Set
$$
 \begin{aligned}
 L_n&=\int (nt^{n-1}-1)2WV/\omega,\\
 A_n&=2n{\cal K}_{n,n,n+1}(X,X),\quad C_n=n{\cal K}_{1,n,n+1}(Z,Y),\\
 B_0&={\cal K}_{1,1,2}(Z,Z)+2\int cV+4\int t(c')^2,\\
 H_n&=L_n+2n\int t^{n-1}(d+\mu c)V-(1-\mu)A_n+\mu(2C_n-B_0).
 \end{aligned}
$$
For $m,n\ge3$, put $L=m+n$, $l=L-1$, $\tau_3=13/10$ and $\tau_j=1$ for $j\ge4$. Use
$$
 G_{mn}=2mnl\big({\cal K}_{m,l,L}(X,Y)+{\cal K}_{n,l,L}(X,Y)\big),
$$
$$
 Q_{mn}=\sum_{\substack{p+q=L\\p,q\ge3}}
 \frac{pq\tau_p\tau_q}{2\tau_m\tau_n}
 \left(\frac ij{\cal K}_{i,i,L}(Y,Y)+\frac ji{\cal K}_{j,j,L}(Y,Y)\right),
 \quad i=\max(m,p),\ j=\max(n,q).
$$
These are (B11), (B12) before the gradient of $d\operatorname{Re} S$, and (B5). For example $WH+\omega\rho\psi=aX(2\operatorname{Re}(F'-a))+Y|F'-a|^2-\mu Z$. The monomial Poisson pairing is (D5) of [coupling](coupling.md). Cauchy–Schwarz in the outer integral and weighted AM–GM on pairs of coefficients give $Q_{mn}$ as in [mixedband, §3](mixedband.md). This is an upper bound, including repeated indices.

The outstanding gradient cost is $2\sum_{n\ge3}I_n|x_n-y_n|^2$ with $I_n=\int t^n(d')^2>0$ by (I7). Absent coefficients are zero. To retain signs choose $7\le L_0\le J\le44$ and $e>0$. For $l\le J$ use
$$
 y_l=(g^2)_l-\sum_{j=5}^{l-2}x_{l+1-j}y_j,\qquad
 (g^2)_l=\sum_{m+n=l+1}x_m x_n ,
$$
where coefficient labels refer to power $l-1$. The term from $(g^2)_l$ is kept with its sign. As in (B10), summing the remaining cross terms first in $j$ and using Young's inequality costs
$$
 e\sum_{j=5}^{J-2} I_j|y_j|^2+
 \frac1e\sum_{j=5}^{J-2}\frac{1}{I_j}
 \left|\sum_{l=j+2}^{J} I_l\bar x_l x_{l+1-j}\right|^2
$$
before multiplying by two. Bound the square by $\mu/(1-\mu)$ times $\sum_{l=j+2}^J (l+1-j)I_l^2|x_l|^2$ using $\sum |x_i|^2/i=\mu/(1-\mu)$. For $l>J$ apply $2|x_l y_l|\le |x_l|^2/e+e|y_l|^2$. Thus the total remaining $|y_l|^2$ price is at most $(1+e)I_l$.

**A recursive improvement.** Decompose $I_l=I_{\max(l,L_0)}+(I_l-I_{L_0})_+$. Since $S/z^2$ is an analytic contraction, multiplying a Taylor truncation of $g$ by this function and projecting gives
$\sum_{l=5}^j|y_l|^2\le\sum_{n=3}^{j-2}|x_n|^2$. Summation by parts bounds the first part of $\sum I_l|y_l|^2$ by
$\sum_n I_{\max(n+2,L_0)} |x_n|^2$.
For the second part initialize $b_l=I_l-I_{L_0}$ for $5\le l<L_0$. In descending order $l=L_0-1,\ldots,7$ add
$$
 \frac{2u_0}{1-u_0}(l+1-j)b_l\quad\text{to }b_j\quad(5\le j\le l-2),
$$
then replace $b_l$ by $2b_l$. The result bounds the second part by $\sum_{5\le l<L_0}b_l|(g^2)_l|^2$. In fact
$$
 |y_l|^2\le 2|(g^2)_l|^2+
 \frac{2\mu}{1-\mu}\sum_{j=5}^{l-2}(l+1-j)|y_j|^2.
$$
This is the same weighted Cauchy–Schwarz inequality. At $5,6$ the coefficients of $T$ and $g^2$ agree exactly. Finally there are $l-4$ ordered pairs in $(g^2)_l$. Bound the squared sum by $l-4$ times the sum of squares. This short recursion avoids charging the lowest orders for an arbitrary product of unit Hardy norm.

Consequently put $b_l=0$ for $l\ge L_0$ and define
$$
 \begin{aligned}
 \Gamma_n&=2n\{(1+{\bf1}_{n>J}/e) I_n+(1+e)I_{\max(n+2,L_0)}\},\\
 E_n&={\bf1}_{n\le J}\frac{2n I_n^2}{e}\sum_{j=5}^{n-2}\frac{n+1-j}{I_j},\\
 h_n&=H_n-\Gamma_n/(1-\mu)-\mu E_n/(1-\mu)^2,\\
 q_{mn}&=Q_{mn}+2(1+e)b_l(l-4)mn/(1-\mu)^2,\\
 g_{mn}&=\left|G_{mn}-{\bf1}_{l\le J}\frac{4mnl I_l}{(1-\mu)^2}\right|.
 \end{aligned}
$$
In particular the sign of the cubic adjustment is fixed before taking the absolute value. In the notation here $g_{mn}$ does **not** include a square-root denominator. We obtain
$$
 D_\theta\ge \sum_n h_n p_n-\sum_{m,n}q_{mn}p_mp_n
       -\sqrt{1-\mu}\sum_{m,n}g_{mn}
             \sqrt{\frac{p_m p_n p_l}{mnl}}.                     \tag{3}
$$
The sums are over ordered pairs. The change from (B13) is a finite extra calculation with the same signed terms. All arguments apply to infinite series. The analytic derivative is in Bergman $L^2$, the real trial with zero trace follows by dilation in (I7), and the pairing and quartic estimates pass by strong convergence of the linear factors in $L^2$, convergence of the squares in $L^1$ and weak lower semicontinuity of the bounded Dirichlet dual norms as in (B4). The estimates below also bound the absolute cubic sum.


## 4. Paying for all resonances

On a positive mass cell choose $\lambda,\beta\ge0$, allowing zero. Define
$$
 \widehat h_j=h_j+\lambda f_j^*,\qquad w_j=1+\beta f_j^* .
$$
On the first cell use $\widehat h=h$, $w_j=1$. We may round both numbers down. The change in (3) can only decrease the right side, and $\sum w_jp_j\le\mu$ by (2). The verifier requires all $w_j>0$.

Write $\epsilon=0.001/A^{3/2}$. It suffices to exhibit nonnegative reserves $b'_j$ with $a_j^*=\widehat h_j-b'_j>0$ such that
$$
 \Delta_{mn}=\frac{a_m^*w_n+a_n^*w_m}{2}-\mu q_{mn}-\epsilon>0,\qquad
 b'_l\ge\frac{\mu(1-\mu)}4\sum_{m+n=l+1}
                         \frac{g_{mn}^2}{mnl\Delta_{mn}} .        \tag{4}
$$
Indeed Young's inequality charges $\Delta_{mn}p_mp_n/\mu$ and the corresponding summand of the reserve times $p_l$. After summing, the weighted diagonal costs at most $\sum a_j^*p_j$, leaving $\epsilon\mu$. Thus (1) is strict however small the positive mass.

The construction in `budget` starts with $b'_3=b'_4=0$ and uses (4) in ascending order for $5\le l\le N=140$. All inputs $m,n$ are at most $l-2$. Off-diagonal pairs are counted twice. On a mass cell $[u,v]$ use $v$ and $v(1-v)$ since $v<1/2$. All $q_{mn}$ have nonnegative upper bounds. For $l>N$ take the same reserve $b'=\lceil 10^{10}\cdot0.065/A\rceil/10^{10}$ at each index. The next section gives the requisite infinite bounds.

## 5. The infinite tail

Let $K$ bound $|X|,|Y|,|Z|$ pointwise for the whole cell and $0\le\mu\le u_0$. The finite tables include all $3\le m\le n\le M=44$. Otherwise $n>M$, so $L\ge M+4$ and no gradient correction to $q_{mn},g_{mn}$ occurs. As in (B6),
$$
 \begin{aligned}
 g_{mn}&\le K^2/2=:g_*,\\
 q_{3n}&\le K^2\left(1/(8\tau_3)+(1-1/\tau_3)/(2(M+4))\right)=:q_3^*,\\
 q_{mn}&\le K^2\left(1/8+(\tau_3-1)/(2(M+4))\right)=:q_4^*
                                      && (m\ge4).
 \end{aligned}
$$
In detail $4ijL|{\cal K}_{ijL}|\le K^2$. Before the $\tau$ weights, each quartic summand is at most $K^2pq/(4ijL)\le K^2/(4L)$. The sum of $pq/(ij)$ is $(mn-6)/(2mn)$ times $L$, by summing $p/m$ up to $p=m$ and $(L-p)/n$ thereafter. At most two terms have $p=3$ or $q=3$.

For $n>N$ use
$$
 H_\infty=\frac{\sin\theta}{\omega}-2\int WV/\omega-\mu B_0 .
$$
The first term is essential since $V_0(1)=1$. We have $|V_0|\le1$ and $|\partial_t V_0|\le0.6 k$. The first assertion follows from subharmonicity of $|V_0|^2$. For the second, the radial derivative in $t$ solves $t f''+2f'=(i\omega/4)f$, so its squared modulus is subharmonic on the four-dimensional ball in squared radial coordinates. The boundary magnitude is $|z I_1(z)/I_0(z)|/2$ with $z=k e^{i\pi/4}$. The barrier at the end of [outer4](outer4.md) bounds this by $(k+1/2+0.28/k)/2<0.6 k$.

If $D_d,D_c$ bound $|d'|,|c'|$ and $T_*$ bounds $n I_n$ for $n>N$, then
$$
 h_n\ge H_\infty-
 \frac{1.2/\sqrt A+2(D_d+u_0 D_c)+u_0 K^2}{N+2}
 -\frac{K^2}{2(N+1)(N+2)}-
 \frac{2(2+e+1/e)T_*}{1-u_0}.                                   \tag{5}
$$
This follows from $|1-V_0^2|\le1.2k(1-t)$, the endpoint conditions, $A_n\le K^2/(2n(n+1))$ and $2|C_n|\le K^2/(2(n+1))$. To bound $nI_n$, expand $(d')^2$ in the degree-100 Bernstein basis. Replace coefficient $j$ by the maximum of the absolute upper bounds from $j$ onward. The resulting polynomial $P$ is nonnegative, decreasing, and dominates $(d')^2$. Since $(n+1)t^n$ is the density of the maximum of $n+1$ independent uniform variables, $T_*=(N+1)\int t^N P(t)dt$ suffices. The code integrates the basis by the beta integral. The same majorant at zero supplies $D_d^2$, and the procedure also gives $D_c^2$.

For $l>N$ the larger input is at least $N/2+1$. The least diagonal after reserves and the least weight on this range, including (5) and the common reserve, are combined with the corresponding quantities for $m=3$ or $m\ge4$ to give a uniform lower bound $\Delta_*>0$. Finally
$$
 \sum_{m+n=l+1}\frac1{mnl}
   =\frac{2(H^{\rm harm}_{l-2}-3/2)}{l(l+1)}
   \le\frac{10}{(N+1)(N+2)} .
$$
Here $H^{\rm harm}_j$ is a harmonic number. The ratio decreases from $l=N+1$ by direct subtraction, and $\log N<5.5$. The verifier checks $5v(1-v)g_*^2\le2\Delta_*(N+1)(N+2)b'$. This proves (4) also for every unlisted output.


## 6. The finite certificate

Run `python -I -B verify_contact4.py` with python-flint 0.9.0 and NumPy, keeping assertions enabled. The [record](verify_contact4-output.txt) lists the two directions of each frequency cell, the input perimeter constant in thousandths and a lower bound on the smallest pair gap in units of $10^{-10}$. Only its sign matters.

**Partition and trial functions.** Starting at $k=5.099$, take steps in thousandths of $k$ of 10 below 5.5, 12 up to 6.05 and $\lfloor 1000k/125\rfloor$ thereafter, shortening the last step to each band endpoint in §1. Test both directions on each closed cell. Divide the mass interval into 56 equal parts up to 6.05 and 24 thereafter. The implementation uses the actual coefficients of the trial polynomials, enforces the two zero traces by construction and checks both suprema are below 0.09. They have degree at most 34.

The lower band starts from the polynomials in [mixed3](mixed3.md), scaled by 25 divided by the middle squared wavenumber. For the upper band use a polynomial approximation to the mode-two correction from the disk resolvent. With
$$
 H_j(s)=\sum_{n\ge0}(s/4)^n j!/(n!(n+j)!),\quad
 s=i(A+B_1)/2,\qquad \mathfrak q=H_1(s)/(2H_0(s)),
$$
the profile motivating the trial is
$$
 \tfrac13\operatorname{Im}
 \left[e^{i\theta/2}\mathfrak q
 \left(\frac{H_2(st)}{H_2(s)}-t\frac{H_1(st)}{H_1(s)}\right)\right].
$$
Use the factors and the blend specified by `default` and `build_trial`. Rounding candidate values to dyadic numbers selects particular real coefficients. The constant term is fixed afterwards. Integer choices of $L_0,J$ are checked. No optimality of these choices is required. The only other uses of floating point select trial parameters or format diagnostics.

**Frequency and mass enclosures.** The three weights are affine in mass. Their products are quadratic and $H_n$ is at most cubic. At each of six equally spaced nodes in $\omega$ (including the endpoints), use the four equally spaced mass nodes and the inverse Bernstein evaluation matrix of degree three. In frequency use the corresponding matrix of degree five. These commute. Take frequency extrema of the tensor coefficients separately for each mass coefficient, then subdivide in mass by nonnegative Bernstein weights. For a mass grid of $s_0$ parts the $j$-th row for subinterval $[i,i+1]$ in grid units consists of the coefficients of
$$
 s_0^{-3}(s_0-i+iX)^{3-j}(s_0-i-1+(i+1)X)^j .
$$
This encloses every point of each real cell. The nonpolynomial gradient charges use outward bounds at the two mass endpoints, including both extremes for the signed correction to $G_{mn}$.

To bound the interpolation error, on the complex disk of radius $\omega/2$ centered at any real $\omega$ in a cell, continue the two signs of the disk response separately. Take their half-sum and their difference divided by $2i$ after opposite constant phase rotations. On that disk each normalized homogeneous response is bounded by $1+k/\sqrt2<13$. Indeed let $R=(-\Delta_B\pm i\omega)^{-1}$. The spectral theorem gives $\|R\|_{2\to2}\le1/\omega$ and
$$
 \|R\|_{2\to\infty}^2\le2\|(-\Delta_B+\omega)^{-1}\|_{2\to\infty}^2
                 \le 1/(2\pi\omega).
$$
For the first inequality factor through the real resolvent and use $(x+\omega)^2\le2(x^2+\omega^2)$. For the second compare the squared kernel norm with $\int_0^\infty t e^{-\omega t}(4\pi t)^{-1}dt$ by Dirichlet heat kernel domination. Subtract the solutions with common boundary value one. The difference is the shifted resolvent applied to the real-frequency solution times the parameter increment up to a unit factor, and the Neumann series costs at most two. The unnormalized $L^2$ norm of that solution is at most $\sqrt\pi$. This proves both the bound and holomorphy.

Thus $|W|,|V|\le13$ and $|X|,|Y|,|Z|<53$ even at the endpoint masses, using $|\omega_{\mathbb C}|\le384$. The kernel estimate in §5 applies with 53 and to mixed endpoint products. The degree-two Bernstein product coefficients are the same-endpoint products and the average of crossed products. Multiplication by mass or one minus mass and elevation to degree three use convex combinations of such terms with the corresponding endpoint factors. The bound 3000 therefore covers every frequency-dependent quantity interpolated, also for each mass coefficient. In detail $|G_{mn}|\le53^2/2$, $|Q_{mn}|\le1.3^2\,53^2/8$, $|A_n|\le53^2/(2n(n+1))$, $2|C_n|\le53^2/(2(n+1))$ and the kernel in $B_0$ costs at most $53^2/8$. For $L_n$ use $4\cdot13^2/12$ since $|\omega_{\mathbb C}|>12$ on the needed cells. The trial gradient in $B_0$ is independent of frequency and has zero interpolation error. For $H_\infty$ use also $|\sin\theta|\le1$.

By Cauchy's derivative estimate and the Lagrange remainder the frequency interpolation error is at most
$$
 3000\left(2(B_1-A)/A\right)^6\,5!/5^6.
$$
The product of the six distances on a unit interval is bounded by $5!/5^6$ by bounding distances separately to the nodes on either side. The inverse Bernstein matrices have maximum absolute row sums below 40 and 6. With the node error below $10^{-10}$, the sum of the displayed bound and $40\cdot6\cdot10^{-10}$ is checked below $10^{-7}$ on every cell. The script uses $10^{-7}$ on the diagonal and $2\cdot10^{-7}$ for the product bounds. For $K$ the radial polynomials are bounded by Bernstein coefficients of degree 90 at both mass endpoints after the frequency transform. An additive $0.001$ covers uniform function errors, since the radial Taylor remainder is bounded before conversion and interpolation of the function at each fixed radius uses only the frequency transform.


**Node arithmetic.** The polynomial numerator of $V_0$ uses degree 34. Its uniform error at real nodes is at most $2\cdot64^{35}/(35!)^2<10^{-15}$ by geometric summation. Denominators are enclosed by degree 60 and a geometric tail. The modulus of $H_0$ exceeds one at all nodes as verified. Before multiplication, the coefficient absolute sums of the five weights $X,Y,Z,W,V$ and the two trial polynomials are checked below 3000.

For powers $t^i,t^j$, the kernel is exactly
$$
 {\cal K}_{mnL}(t^i,t^j)=\frac1{4(m+i)(n+j)(L+i+j)}.
$$
`kernels` and `contract` use integer matrix products to evaluate these formulas and the ordinary radial moments. The scale is $P=10^{23}$. Each real polynomial coefficient is approximated with error below $2/P$ (checked with Arb). Each direct integration entry has rounding error at most $2/P$, including differences of two moments. The only nested kernel approximation is $Q_{mn}$. For a fixed $L$ the diagonal kernels are first rounded down in units $1/P$, the coefficients multiplying them are rounded down at that same scale and their matrix product is divided by $P$ rounding down. Its weights before rounding have total sum at most
$$
 \tfrac{1.3^2}2\,(L-5)L^2\le0.845\cdot83\cdot88^2=543125.44.
$$
Indeed $pq(i/j+j/i)\le pi+qj\le L^2$ since $p\le i,q\le j$. Before aggregation there are at most $2(L-5)\le166$ separately rounded contributions to the coefficients. Each diagonal kernel entry is bounded by one. Including the last division gives entry error at most $(543126+166+1)/P<544100/P$. Contraction with the two coefficient vectors costs less than $5\cdot10^{-11}$ from this error, using $3001^2$ for their product of absolute sums. In the symmetric kernel the off-diagonal products are counted twice, already covered by that norm bound.

For clarity, the input polynomial rounding changes each function by at most $70/P$. Together with the Taylor remainder, this changes each weight by less than $2\cdot10^{-15}$. At real nodes the weights are bounded by two by the $K$ check and $|V_0|\le1$. The corresponding bilinear errors are bounded by applying the kernel and moment bounds to one changed factor at a time. A product changes by at most $10^{-14}$ in supremum before applying each normalized moment separately. Count $nt^{n-1}-1$ as a difference of two unit-mass moments. The normalized bilinear forms for $G,Q$ have norm at most one by §5 and the coefficient estimate with $\tau$ above. The other formulas use fewer than 20 such terms with multipliers of modulus at most two after normalization. Their direct entry rounding costs at most $2\cdot3001^2/P$ per term. This gives the claimed $10^{-10}$ node allowance. Remaining enclosures use 192-bit Arb or integers. For the mass subdivision, the only fixed-size integer matrix products have input magnitude $<100\cdot10^{10}$ and nonnegative row sums at most $56^3$, giving a strict signed 64-bit bound. The budget recursion uses Python integers.

**Outcome.** All 215 closed cells in $k$ passed for both directions. There were $178\cdot56+252\cdot24=16016$ mass tests. The smallest recorded lower bound on a pair gap after subtracting the strict allowance was $122856\cdot10^{-10}$. The margin refers only to the certificate. Combining (4), (3) and the phase argument proves strict comparison for each nondisk. The area normalization, the PDE and its integral are translation invariant, so equality occurs precisely for a translated disk.

The proof was developed with OpenAI Codex, including separate AI cross-checks. It is an author-supplied computer-assisted argument. It has not been formalized in a proof assistant or externally reviewed as a full solution. Previous partial results and their priorities are recorded in the accompanying guide.
