# Real shifts and the perimeter at a possible contact

Zongzheng Zhang, Tsinghua University  
Further comparison for [PC-90962](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605)

**Theorem.** Let $\Omega$ be a bounded open convex planar domain of area $\pi$, and $B$ the unit disk. Denote the integral of the zero-trace solution of $(-\Delta+i\omega)u=1$ by $Q_\Omega$. Then
$$
 r=\frac{P(\Omega)}{2\pi}\ \ge\ 1.04
 \quad\Longrightarrow\quad
 |Q_\Omega(\omega)|<|Q_B(\omega)|\qquad(\omega\ge0).
$$
The comparison also holds under any of the following conditions, where $k=\sqrt\omega$.
$$
\begin{array}{ll}
 r\ge1.030 & k\ge 5.5,\\
 r\ge1.020 & 6.3\le k\le7.5,\\
 r\ge1.015 & 7\le k\le7.5,\\
 k(r-1)\ge0.182 & k\le7.5 .
\end{array}
$$
In particular a nondisk at any first contact with the disk must have perimeter strictly below $2.08\pi$. The estimate does not resolve the comparison for all smaller perimeters.

We combine a family of lower bounds for real resolvents with upper bounds from the [translated Brownian hull](heat_extra.md) and the [angular cover](angles.md). The real resolvents are taken at several shifts of the same Dirichlet spectrum. At zero shift the inequality is a lower bound for torsional rigidity.

## 1. Trial functions constant on inner parallel curves

Write $k=\sqrt{\omega}>0$, $\delta=r^2-1$, and let $\lambda$ denote a Dirichlet eigenvalue sampled with probability equal to the squared integral of its real normalized eigenfunction divided by $\pi$. Put $y=\lambda/k^2$ and $[f]=\pi^{-1}\int_\Omega f$. For any polynomial $g$ with real coefficients and $g(1)=0$ we have, for $\sigma\ge0$,
$$
 \mathbb E\frac{1}{y+\sigma}
 \ \ge\
 \int_0^1 \left(2g(v)-\sigma g(v)^2-
         \frac{4}{k^2}(v+\delta)g'(v)^2\right)dv .              \tag{R1}
$$

Indeed let $d$ be distance to the boundary, $a(t)=|\{d>t\}|/\pi$, and $P(t)$ the perimeter of that set up to extinction. The coarea formula gives $a'=-P(t)/\pi$ almost everywhere since $|\nabla d|=1$ almost everywhere. The sets are convex and nested. If $b>t$ is before extinction then the inner set at $b$ plus a disk of radius $b-t$ lies in the inner set at $t$. By the width formula this gives $P(b)+2\pi(b-t)\le P(t)$. Thus
$$
 P(t)^2-4\pi^2a(t)\le P(0)^2-4\pi^2=4\pi^2\delta .
$$
For example one can differentiate the left side on compact subintervals before extinction. Perimeter is concave there by Minkowski interpolation and the width formula, so is locally absolutely continuous. Its derivative is at most $-2\pi$, and the expression is nonincreasing. At zero use convergence of the inner parallel bodies.

Under normalized area, $v=a(d)$ is uniform on $[0,1]$ by coarea and the monotone change of variable. In particular $g(a(d))$ is an admissible zero-trace test and
$$
 [|\nabla g(a(d))|^2]\le 4\int_0^1(v+\delta)g'(v)^2\,dv .
$$
The left side of (R1) is the supremum of $2[f]-\sigma[f^2]-[|\nabla f|^2]/k^2$ over real $H^1_0(\Omega)$, by completing squares in the spectral expansion. This proves (R1), including for nonsmooth convex domains.

For perspective, at $\sigma=0$ and $\delta>0$ the choice $g'(v)=-k^2v/(4(v+\delta))$, $g(1)=0$, is admissible by the same reasoning. It gives
$$
 \frac{Q_\Omega(0)}{\pi}\ge
 \frac18-\frac{\delta}4+\frac{\delta^2}4\log\frac{1+\delta}{\delta}.
$$
The certificate below uses only polynomial trials, so logarithm evaluations are unnecessary.

## 2. The scalar certificate

The [angular comparison](angles.md) proves strict comparison for $r\ge1.055$ at every frequency and for $r\ge1.030$ if $\omega\ge55$. For $\omega\le14$ use the [reciprocal-derivative comparison](inverse.md). Both transition points $\sqrt{14},\sqrt{55}$ lie inside the tested $k$ range. We check the following four closed bands, in each case assuming $r\le1.055$ and either $r\ge r_0$ or $k(r-1)\ge0.182$.
$$
\begin{array}{c|cccc}
 k&[3.7,5.5]&[5.5,6.3]&[6.3,7]&[7,7.5]\\ \hline
 r_0&1.040&1.030&1.020&1.015
\end{array}
$$
Together these comparisons imply all the claims.

The [integer rows](contact.json) and the [verification program](verify_contact.py) use the following conventions. Set $Q=10^9$, $A=2^{20}$ and $V=10^7$. Each row consists of an initial node index, a direction index $q$, a positive constant and a list of positive-weight terms. Divide the constant and all weights by $Q$. The direction is $\phi=2\arctan(q/A)$. The first test, with lower endpoint $y_0$ specified by the initial index, is
$$
 \frac{\cos\phi+y\sin\phi}{1+y^2}\le c+\sum w_j f_j(y)
 \qquad(y\ge y_0).                                             \tag{R2}
$$
Each term has type, integer parameter, integer weight and, for type 4, a trial vector. For types 0 through 3 the parameter divided by 100 is $p$. Use $L,J,G_0,G_1$ respectively at $p^2y$, as in (E1) of the heat note. For type 4 the parameter divided by 100 is $\sigma$. Use $f_j(y)=-1/(y+\sigma)$ and use the vector divided by $V$ as the coefficients $c_i$ of
$$
 g(v)=\sum_{i=1}^9 c_i(1-v^i)
$$
in (R1). Thus the upper bound for the expectation of type 4 is precisely the negative of the right side of (R1).

For the first test use the shared octave grid from $2^{-4}$ through $2^{20}$ with $N=256$ steps per octave. The array begins at index zero and has 6145 entries. The initial index may be any node except the last. For the function $D(y)$ equal to $y$ times the difference of the right and left sides of (R2), put $M=2+\sum w_j C_j$. For the four thermal kernels use $C_j=2,20,3,36$ respectively as proved in the heat note. For type 4 with zero shift take $C_j=0$. For positive shift use
$$
 y\frac{d^2}{dy^2}\left(\frac{-y}{y+\sigma}\right)
   =\frac{2\sigma y}{(y+\sigma)^3}\le\frac{8}{27\sigma}.
$$
Thus $D''\le M/b$ on an octave $[b,2b]$. Testing $D(y)/y\ge M/(8N^2)$ at the nodes from $y_0$ onwards suffices by the secant interpolation bound, including on the first partial octave. Above $2^{20}$ the projection is at most $2^{-20}$, each type 4 term before weighting is at least $-2^{-20}$, and the two possibly negative thermal kernels are bounded below by $-10^{-15}$ as in the heat note. The verifier checks the resulting inequality on $c$.

## 3. Averaging and the continuous angular cover

On a cell $k\in[l,h]$ use only rows with $y_0h^2\le5.78$, since Faber–Krahn gives $\lambda\ge5.78$ as in the reciprocal-derivative comparison. Let $z=pr/k$ and $z_+=1.055p/l$. For the four thermal kernels the upper bounds are
$$
 \begin{array}{c|l}
 0 & 1-2.25675z+1.387 z^2\\
 1 & -(p/k)^2/2+(T(2z_+)+U(z_+))/2\\
 2 & 1-1.128375 z+T(z_+)\\
 3 & 1-2.25675 z+T(2z_+)
 \end{array}
$$
by (E1), dropping the maximum with zero in the second line. Both tail functions are increasing.

For type 4 write $L=\int g$, $M=\int g^2$, $D=\int v(g')^2$ and $E=\int(g')^2$ over $0\le v\le1$. Its upper bound is
$$
 \sigma M-2L+\frac{4}{k^2}(D-E+r^2 E).
$$
For instance the entries of the three quadratic forms $M,D,E$ for indices $i,j$ are
$$
 1-\frac1{i+1}-\frac1{j+1}+\frac1{i+j+1},\qquad
 \frac{ij}{i+j},\qquad\frac{ij}{i+j-1}.
$$
All coefficients are computed as fractions. Dropping the frozen positive tails for a moment, the combined expression has the form
$$
 C+B r/k+(D_0+D_1 r^2)/k^2,\qquad B\le0,\quad D_1\ge0.
$$
Thus it suffices to test the two endpoints in $r$ by convexity. On $k\in[l,h]$ the interval used is $[\min\{r_0,1+0.182/h\},1.055]$. It contains all perimeter ratios required anywhere in the cell. For fixed $r$ it is convex in $1/k$ if $D_0+D_1 r^2\ge0$ and decreasing in $1/k$ otherwise. Either way the maximum is attained at an endpoint. The verifier uses the four corners and adds the upper bounds for the tails. The resulting total $U_i$ bounds the projection of $F_\Omega=i\omega Q_\Omega/\pi$ onto direction $\phi_i$.

As in the angular comparison, let $B_*$ be the disk modulus lower bound at $l$, using the positive series through index 64. It applies to the full cell by monotonicity. If $b=\tan(\arg F_\Omega/2)$, the row proves the claim wherever
$$
             2B_*(b-q/A)^2<B_*-U_i .
$$
Indeed $0\le b\le1$ and the angle difference has cosine at least $1-2(b-q/A)^2$. Use $S=10^{15}$, $H=2^{28}$. Bounds on the two sides are rounded outwards with $d=Q S B_*$ and $u_i=Q S U_i$ integers. If $u_i<d$, the interval for $Hb$ has center $Hq/A$ and integer radius
$$
 \left\lfloor\sqrt{\left\lfloor ((d-u_i)H^2-1)/(2d)\right\rfloor}\right\rfloor .
$$
The subtraction ensures strictness at both endpoints. The verifier checks that these closed intervals cover the full real interval $[0,H]$. If needed the frequency cell is split into closed children with a common endpoint. The cell endpoints are integer multiples of $10^{-6}$.

## 4. Reproduction and scope

Run from this directory with Python 3.10 or newer and assertions enabled.

    python -I -B verify_contact.py

This uses the existing integer routines in [verify_heat_extra.py](verify_heat_extra.py), [verify_angles.py](verify_angles.py) and their dependency [verify_stronger.py](verify_stronger.py). The heat kernels are rounded down for (R2), and the rational type 4 kernel uses floor division including for negative values. For the expectation bounds the coefficients $C,B,D_0,D_1$ are rounded upwards before substitution of the positive arguments. This preserves $B\le0$ and $D_1\ge0$. The [run log](verify_contact-output.txt) reports 128 directions and 1051 accepted cells. The optional search (ancillary file `search_contact.py` omitted) uses numerical optimization to find candidate inequalities. No optimization accuracy is assumed in the proof.

The estimates concern all convex domains in the stated range. No regularity, symmetry, spectral truncation or condition on the number of angular modes is imposed. The proof does not assume the existence of a first contact.
