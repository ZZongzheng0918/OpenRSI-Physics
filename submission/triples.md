# A cubic identity for resonant log-radius perturbations

Zongzheng Zhang, Tsinghua University  
Research supplement for [PC-90962](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605)

Use the normalization of [the cylinder proof](shear-source.md).
Thus $B$ is the unit disk, $\Omega$ a bounded open convex section
of area $\pi$, $k=\sqrt\omega$ and $d=P(\Omega)/(2\pi)-1$.
The comparison is of the moduli of the integrated Dirichlet
responses to $(-\Delta+i\omega)u=1$. In this note $\Omega$
is not a disk.

**Theorem.** Strict comparison $|Q_\Omega|<|Q_B|$ holds if
$d\le0.0008$ at any frequency, if $d\le0.001$ for $k\ge22$,
or for every convex section if $\omega\ge1100$.

Here is a separate all-frequency result on low harmonics.
Take an interior origin, write the polar radius as $e^h$ and
suppose $h_1=h_{-1}=0$. Subscripts denote Fourier coefficients
using angular average. Put
$$
 \sigma^2=\sum_m m^2|h_m|^2,\qquad
 S^2=\sum_{|m|\ge4}m^2|h_m|^2 .
$$
Strict comparison holds if **any column** is satisfied.
$$
 \begin{array}{c|rrrrrr}
 \sigma\le&0.080&0.090&0.100&0.105&0.110&0.120\\
 S/\sigma\le&0.150&0.100&0.070&0.050&0.030&0
 \end{array}                                                     \tag{T5}
$$
In particular the second and third harmonics can occur
simultaneously at any relative phase. The first five columns
permit infinitely many additional harmonics.

We use the [low-frequency comparison](mixed3.md) and
[the two-time heat bounds](outer3.md) at the ends. The main
new step is a bound on all the three-mode interactions beyond
the exact quadratic term (Cyl9). It will also
prove the following sufficient graph conditions, again with
vanishing first harmonic. In a row all four bounds are required.
Write $\rho=(\operatorname{ess\,sup}h'-\operatorname{ess\,inf}h')/2$.
$$
 \begin{array}{r|rrrr}
 k & \|h'\|_\infty\le\delta& \sigma\le s_* & \|h\|_\infty\le H &\rho\le r_*\\ \hline
 [4.69,22]&0.336&0.051&0.057&0.297\\
 {[22,67.5]}&0.365&0.057&0.065&0.320
 \end{array}                                                       \tag{T6}
$$
The arguments below use Lipschitz graphs. In particular they do
not require strictly positive curvature.

## 1. The cubic polynomial

Use $s=ik^2$, $V_j(t)$, $D_j$, $W_j$, $A$, $b_j$ from the cylinder
proof. Write $\alpha=A/|A|$, $p=1+D_1$, $q=1/p$, and set
$$
 L_j=D_j-D_1,\quad U_j^*=L_j+s\partial_s L_j,\qquad
 W^*=2s\partial_s D_1-D_1-1/2 .
$$
The stars on these last two symbols distinguish them from the
response profiles. Let $\mathcal D$ have Fourier multiplier $D_{|m|}$.
For
$$
        \mathcal Z=(1-Q_\Omega/Q_B)/(2|A|)
$$
the quadratic term is $\alpha\sum_m L_{|m|}|h_m|^2$. We claim
that the cubic term is $\alpha$ times
$$
 \mathcal T(h)=\left\langle h(h')^2-h(\mathcal D h)^2
            +p h^2\mathcal D h-\frac{p^2+2p-s-2}{3}h^3\right\rangle .
                                                                   \tag{T7}
$$
The homogeneous terms here are taken after subtracting the
first-order area multiplier times the **exact** area difference.

To see this, first take a trigonometric polynomial $h$ and move
the log radius to $\epsilon h$, temporarily allowing area change.
Let $u_\epsilon$ be the solution, $\tau=\log r$ in physical
coordinates, and $Q(\epsilon)$ the integral. By the first
variation in [the extremal note](extremal.md), or direct
differentiation of the equation,
$$
 Q'(\epsilon)=2\pi\left\langle
       h(1+\epsilon^2(h')^2)
       (\partial_\tau u_\epsilon|_{\tau=\epsilon h})^2\right\rangle .
$$
Indeed the normal component of the velocity times the line element
is $he^{2\epsilon h}\,d\theta$ and the gradient is normal at the wall.
At $\tau=0$ the first three radial derivatives of the disk solution
are $-q,-1,-2-sq$. The first and second Eulerian coefficients of
$u_\epsilon$ are homogeneous solutions with disk boundary values
$q h$ and $h^2/2-qh\mathcal D h$, respectively, by expanding the
zero boundary data. These finite sums extend past the unit circle.
Their approximation has trace error $O(\epsilon^3)$ in every
fixed smooth norm, hence also gradient error $O(\epsilon^3)$
at the moving boundary by elliptic regularity on a uniformly smooth
family, or by pulling back to the disk with a smooth cutoff near
the origin. Thus $\partial_\tau u_\epsilon/q$ there has coefficients
$$
 -1,\quad (\mathcal D-p)h,\quad
 -(p+s/2)h^2+h(sh-h'')+\mathcal D(ph^2/2-h\mathcal D h).
$$
Subtract $q^2$ times the area derivative. At order two in the
derivative, use bilinear symmetry of $\mathcal D$ and
$\langle h^2 h''\rangle=-2\langle h(h')^2\rangle$.
Integration in $\epsilon$, with the sign of $1-Q/Q_B$, gives
(T7) since $A=\pi q^2/Q_B$.

In the pulled-back energy the only pure area term is proportional
to $\langle e^{2h}-1\rangle$. Indeed for variable area the formula
in §4 of the cylinder proof reads $Q=|\Omega|/s-2\pi\mathcal L_h/s^2$.
The first-order coefficient determines this proportionality, as
the rest starts quadratically. The correction to the stationary
trial starts in order four since the residual starts quadratically.
Thus (T7) also equals the normalized cubic terms of that trial.
This identifies the polynomial whose higher-order errors will be
estimated in §3. The identities extend to Lipschitz $h$ by smooth
Fourier means, converging uniformly and in $H^1$ with uniformly
bounded slopes and almost everywhere derivative convergence.
The trial fields converge in the energy norm by (Cyl8) with the
mode estimates below, and products with the slopes converge in
$L^2$ by dominated convergence on the limiting fields.

## 2. Summing the interactions

Let $\mathcal B=\sum_{|m|\ge2} b_{|m|}|h_m|^2$, where
$b_j=\operatorname{Re}(\alpha L_j)$, and put
$\beta_m=b_{|m|}|h_m|^2/\mathcal B$ for $|m|\ge2$,
$\beta_0=|h_0|^2/(k\mathcal B)$. The nonconstant weights sum
to one. All $b_j$ with $j\ge2$ are positive by §5.
For $i,j\ge0$, $n=i+j$, write
$$
 \begin{aligned}
 F_{ij}&=W^*+U_i^*+U_j^*+U_n^*
            +\tfrac12(L_n-L_i-L_j)^2-2L_i L_j,\\
 G_{ij}&=F_{ij}+2L_i L_j,\qquad
 R_j^*=\frac{|L_j|^2}{j b_j}\quad(j\ge2).
 \end{aligned}                                                     \tag{T8}
$$
By the Riccati identity $2s\partial_sD_j=j^2+s-D_j^2$,
$F_{ij}$ is three times the symmetrized multiplier of (T7) at
$(i,j,-n)$. Indeed the derivative term gives $i^2+ij+j^2$
after multiplication by three. The other terms give minus the
three pairwise products of $D_i,D_j,D_n$, plus $p$ times their sum
minus $p^2+2p-s-2$. Consequently
$$
 \begin{aligned}
 \mathcal T={}&F_{00}h_0^3/3+2 h_0\sum_{j\ge2}F_{0j}|h_j|^2\\
 &+2\sum_{i,j\ge2} F_{ij}\operatorname{Re}(h_i h_j\bar h_{i+j}).
 \end{aligned}
$$
The final sum is over ordered pairs. Introduce $g=h'$ for (T6),
and for (T5) remove from $h'$ both signs of orders 2 and 3.
Let $s_g=\|g\|_2$ and $\rho_g$ be half its essential oscillation.
Only coefficients of order at least four occur as outputs.

Section 5 proves
$$
  \sup_{n\ge4}\sum_{i+j=n,\ i,j\ge2}
       \frac{|G_{ij}|^2}{2n^2 b_i b_j}\le 2.32^2 .                 \tag{T9}
$$
By Cauchy–Schwarz for each output, and then again over the outputs,
the $G$ contribution divided by $\mathcal B$ costs at most
$2.32 s_g$. Indeed $\sum_{n\ge4} n^2|h_n|^2\le s_g^2/2$
and $\sum_{i,j\ge2}b_i b_j|h_i h_j|^2=\mathcal B^2/4$.

For the separated product in (T8) let
$H_+(t,\theta)=\sum_{j\ge2}L_j h_j e^{-jt+ij\theta}$.
If $c$ is the midpoint of the essential range of $g$, then
$$
 \sum_{i,j\ge2}L_i L_j h_i h_j\bar h_{i+j}
     =\mathrm i\int_0^\infty\langle (g-c)H_+^2\rangle\,dt .
$$
Here $\mathrm i$ is the imaginary unit. For every output $n=i+j\ge4$,
$g_{-n}=-\mathrm i n\bar h_n$ and $\int_0^\infty e^{-nt}dt=1/n$.
The constant $c$ drops out. In contrast, the integral of
$\langle|H_+|^2\rangle$ equals $\sum_{j\ge2}|L_j h_j|^2/(2j)$.
Thus the displayed sum has modulus at most
$\rho_g\sum_{j\ge2}|L_jh_j|^2/(2j)$. Write $S_+$ for that sum
and $S_-$ for the one with reflected graph, conjugating the $h_j$
but keeping the same $L_j$. The product contribution is
$-2(S_++S_-)$, so after division by $\mathcal B$ its cost is at most
$\rho_g\sum_{|m|\ge2}R_{|m|}^*\beta_m$. We retain twice this
bound in (T10) to match the conservative certificate.
Truncations of $H_+$ converge in $L^2(dt\,d\theta)$ by the displayed
squared norm and $g$ is bounded. The series on the left also converges absolutely. With $A_j=L_jh_j$, its absolute sum is at most $\|A\|_2^2\sum_n|h_n|$ by Cauchy–Schwarz at each output. This is finite since $L_j=O(j)$ and $h$ is Lipschitz. The identity thus applies by passage
to the limit without absolute summability of the slope coefficients.

Finally §5 gives $|F_{0j}|\le 8 b_j$ for $j\ge2$ and
$k|F_{00}|/3<2$. We obtain
$$
 \frac{|\mathcal T|}{\mathcal B}\le
 (8+2\beta_0)|h_0|+2.32 s_g+
     2\rho_g\sum_{|m|\ge2}R_{|m|}^*\beta_m .                      \tag{T10}
$$

## 3. A projected estimate on the stationary correction

Write $\nabla_h v=(v_t,v_\theta+h'v_t)$, $j=e^{2h}$ and
$D v=k e^{-t+h}v$. The bilinear form $a_h$ in the cylinder proof
has gradient part $\int\nabla_h v\cdot\nabla_h w$ and mass part
$i\int Dv\,Dw$. We use a simple estimate. Suppose
$a_h(e,v)=\ell(v)=\int(F\cdot\nabla_h v+M Dv)$ on zero-trace tests.
Write $a=\operatorname{Re}e$, $b=\operatorname{Im}e$ temporarily.
For $\eta>0$ put $P_\eta=((1+\sqrt{1+\eta^2})/2)^2$.
Then
$$
 \operatorname{Re}a_h(e,e)-\operatorname{Re}\int F_2^2
       \le P_\eta(\|F\|^2+\|M\|^2/\eta).                           \tag{T11}
$$
Indeed $\ell(\bar e)=\|\nabla_h e\|^2+i\|De\|^2$, so
$$
 \operatorname{Re}a_h(e,e)=
 2\operatorname{Re}\ell(a)+\eta\operatorname{Im}\ell(\bar e)
                   -\|\nabla_h e\|^2-\eta\|De\|^2 .
$$
Complete squares in the gradients of $a,b$ separately. For a
component $X+iY$ of $F$ the upper bound is
$(X+\eta Y/2)^2+\eta^2X^2/4$. For the second component subtract
$X^2-Y^2$, interchanging the diagonal entries of the matrix.
Both largest eigenvalues are $P_\eta$. For the mass the cost is
the same quadratic divided by $\eta$. This proves (T11).
Omitting the subtraction and rotating both $e,\ell$ by any phase
also gives $|a_h(e,e)|\le P_\eta(\|F\|^2+\|M\|^2/\eta)$.

Apply this to the residual of §5 of the cylinder proof, scaled
by $\sqrt{\alpha}/(D_0\sqrt{\mathcal B})$. The sign of the solution
to the residual equation is immaterial since its energy is quadratic.
Before scaling we have exactly
$$
 F=(h' B,h'w_t),\qquad
 M=i k e^{-t-h}\{(j-1)w+(j-1-2h)y_0\}.
$$
Here $B$ denotes the angular gradient of the linear trial as
in that proof. In particular the apparent extra $(h')^2 w_t$
in the first component is already contained in the second
component acting on $\nabla_h v$. The subtracted square in
(T11) is precisely the quartic angular term of the trial.
The trial-to-stationary change has negative sign.

Use $Y,U,Z,M_0$ for the four normalized norms of §3 of
[the band estimate](bands.md), reserving $M_0$ for the fourth
norm to avoid confusion with the mass source above. Put
$G^2=(\|h' B\|^2+\|h'w_t\|^2)/(|D_0|^2\mathcal B)$.
The total possible decrease in the real part of $\mathcal Z/\mathcal B$
after the quadratic and cubic terms is bounded by
$$
 P_\eta G^2+2H^2 e^{2H}
 \left[1.67Z^2+0.67M_0^2+\frac{4P_\eta}{\eta}(Z^2+M_0^2)\right].    \tag{T12}
$$
In fact the mass source after scaling has norm at most
$2He^H(Z+M_0)$, by $|(j-1)e^{-h}|\le2He^H$ and
$|(j-1-2h)e^{-h}|\le2He^H |h|$ from Taylor's integral
remainder. The trial mass terms beyond cubic order cost at most
$2H^2e^{2H}(Z^2+4M_0 Z/3)$ by the next Taylor remainder.
Use $2M_0Z\le M_0^2+Z^2$ in both estimates.
For the absolute error add at most $G^2$ to (T12), for the
unsubtracted angular term.

## 4. Combining the costs

Let $f=h-h_0$. Area gives $h_0=-\frac12\log\langle e^{2f}\rangle$,
so $0\le-h_0\le e^{2\|f\|_\infty}\langle f^2\rangle$.
When $\|f\|_\infty\le0.11$ this gives
$$
 |h_0|\le0.32\sigma^2,\qquad
 \beta_0\le \frac{e^{4\|f\|_\infty}\sigma^2}{4\cdot0.71},
$$
using $\langle f^2\rangle\le\sigma^2/4$ and §5.
By Cauchy–Schwarz $\|f\|_\infty\le
\sqrt{\pi^2/3-2}\,\sigma$. Thus in (T6) $\beta_0\le0.48 s_*^2$
since $\|f\|_\infty<0.065$. In (T5) use instead
$\|f\|_\infty\le0.85\sigma+0.76 S$, by splitting the sum after
order three. Consequently $\beta_0\le0.65\sigma^2$ and $H=0.85\sigma+
0.76 S+0.36\sigma^2$ suffices with $H<0.11$ in every column.
In both cases $(8+2\beta_0)|h_0|\le3\sigma^2$.

The target is to show that the sum of (T10), (T12), the constant
quadratic cost $0.7\beta_0$, and $30\cdot0.45\sigma^2/k$ is strictly
less than one. Indeed the nonconstant quadratic contribution
to the real part of $\mathcal Z/\mathcal B$ is one. For the
absolute value this term costs at most $2.75$, and by the preceding
paragraphs the additional cost beyond one for the other terms
is at most $G^2<1$. Thus $|\mathcal Z|\le5\mathcal B$.
Since $\mathcal B\le0.45\sigma^2/k$ and $|A|\le1.2$, the
target implies $\operatorname{Re}\mathcal Z>|A||\mathcal Z|^2$.
This is equivalent to strict amplitude comparison.

### 4.1. General mixtures

In (T6) take $\eta=0.42$ and $t_*=0.06$. Set $w_*=0.100$ in
the first row, $0.085$ in the second. Use $(Y_n,U_n,Z_n,M_n)$
as defined immediately before (E4) of the band estimate, with
$b_0=1/k$ for the weight only. By Parseval the four squared
norms have upper bounds given by the $\beta_m$ sums of their
squared mode estimates. For $G^2$ use
$$
      G^2\le\sum_m\beta_m g_{|m|}(Y_{|m|}^2+U_{|m|}^2),
$$
where the three factors are
$$
 \begin{aligned}
 g_0&=(1+1/w_*)(1+1/t_*)s_*^2,\\
 g_2&=(1+1/w_*)(1+t_*)\,2s_*^2,\qquad
 g_n=(1+w_*)\delta^2\quad(n\ge3).
 \end{aligned}
$$
Indeed separate the orders at least three from the rest, then the
two modes of order two from the mean, as in (E6). Multiplication
by $h'$ on a function of modes $\pm2$ costs at most $\sqrt2\,s_*$
in norm. This argument applies to the two-component field as well.

Thus evaluate $2r_*R_n^*$ plus (T12) mode by mode using $G^2$
replaced by $g_n(Y_n^2+U_n^2)$. Take the maximum over $n\ge2$.
Add $0.48s_*^2$ times the zero-mode value of (T12) and add
$$
          2.32s_*+3s_*^2+0.48s_*^2\cdot0.7+0.45s_*^2\cdot30/K,
$$
where $K$ is the row's lower endpoint. The [joint verifier](verify_joint.py)
checks this sum is less than one on every closed cell.
This proves (T6).

### 4.2. Dominant second and third harmonics

Write $h=h_0+h_L+h_T$ with low absolute orders 2 and 3 and all
higher orders in the tail. In the column with limits $s_*,v_*$ in
(T5) use $T_*=s_* v_*$ and
$$
  \sum_{|m|\ge4}\beta_m\le
     b_*=\frac{0.45v_*^2}{0.17(1-v_*^2)} .
$$
Here $k b_n/n^2\ge0.17$ at $n=2,3$ by §5. The log radius of a
convex section satisfies $h''\le1+(h')^2$ in distributions,
by applying the support inequality to the polar support $e^{-h}$
and the chain rule. Equivalently one can first smooth the polar
support by circular convolution. Then the positive radii and
derivatives converge uniformly and in $L^2$ respectively.
For $u=h'$ this also gives $(\arctan u)'\le1$ by the smooth
approximation. At a positive value $a$ trace backward at least
$\arctan a$ radians. The slope there is bounded below by
$\tan(\arctan a-t)$ at backward distance $t$. For a negative
value use the forward direction with signs reversed. Hence
$a-\arctan a\le2\pi \sigma^2$ for either absolute extreme.
In this argument and §6 the representative inequality holds
at Lebesgue points by the distributional derivative bound.
Thus $\|h'\|_\infty\le0.705$ when $\sigma\le0.12$, since
$0.705-\arctan(0.705)>0.0909>2\pi(0.12)^2$.

By Cauchy–Schwarz $\|h_L''\|_\infty\le\sqrt{26}\sigma$, so
$h_T''\le2.11$. For $g=h_T'$ the positive and negative extreme
values give disjoint triangular bounds on the squared integral,
of areas $a^3/(3\cdot2.11)$ and $b^3/(3\cdot2.11)$ for absolute
extremes $a,b$. This follows by the same one-sided derivative
argument, and the intervals are disjoint up to endpoints
because the signs differ. Thus
$$
 \rho_g\le(3\pi\cdot2.11 T_*^2)^{1/3},\quad
 \|h'\|_\infty\le D_*=2s_*+(6\pi\cdot2.11 T_*^2)^{1/3}.
$$
Use $s_g\le T_*$ in (T10), and
$\sum R_{|m|}^*\beta_m\le0.69+0.40b_*$ over nonconstant modes.

For real functions $v$ supported on $\{\pm2,\pm3\}$ one has
$\langle v^4\rangle\le(9/4)\langle v^2\rangle^2$. Indeed if
the two energies are $A,B$ the fourth moment is
$3(A^2+B^2)/2+6AB$. Hence multiplication by $h_L'$ on these
four modes costs at most $1.5s_*$ in norm by Hölder, also
for complex fields by treating components separately.
Multiplication by $h_T'$ on the same modes costs at most $2T_*$.
By §5 the following estimates therefore suffice with $b_0^*=0.65s_*^2$.
$$
 \begin{aligned}
 G&\le(1.5s_*+2T_*)\sqrt{2.20^2+1.07^2}
      +D_*\sqrt{b_*}\sqrt{1.79^2+0.97^2}+1.94s_*\sqrt{b_0^*},\\
 Z^2&\le1.15^2+1.94^2 b_0^*,\qquad
 M_0^2\le1.07^2+0.98^2 b_0^* .
 \end{aligned}
$$
Take $\eta=0.70$, use $k\ge4.69$ in the target, and substitute
the stated column bounds. The joint verifier checks that each
result is below $0.97$. For $k<4.69$ or $k>67.5$ use the global
end estimates. This proves (T5).

## 5. Mode estimates, certificates and tails

The three new verifiers use python-flint 0.9.0 with assertions
enabled. The cells in $k$ have endpoints in thousandths. Starting
at the left endpoint of a band in those units, increase by its
integer quotient by 120, clipping to the end of the band. The
[recorded cubic test](verify_triples-output.txt) lists the nine
bands. In a cell $[l,h]$ use $N=\lceil14 h\rceil$ with $h$ here
in ordinary units. The 327 closed cells cover $[4.69,67.5]$.

### 5.1. Enclosing the disk data

At $s_0=iw$, $w=(h^2+l^2)/2$, use the disk recurrence of (3)
in [the stability proof](proof.md), started at $J=N+55$
with $|D_J-J|\le w/(2J+2)$. Set $s=s_0(1+u)$ with
$|u|\le\epsilon=(h^2-l^2)/(2w)$. For $t=D_j(s_0)$ the first
four Taylor coefficients of $D_j$ in positive degrees are
$$
 a=(j^2+s_0-t^2)/2,\quad b=(s_0/2-(1+t)a)/2,\quad
 c=(-(2+t)b-a^2/2)/3,\quad d=(-(3+t)c-ab)/4 .
$$
These follow from the Riccati identity. Each positive-degree
coefficient has modulus at most $\operatorname{Im}t$.
Indeed the Wronskian gives
$$
 D_j(s)-D_j(s_0)=(s-s_0)\int e^{-2t'} V_j(s,t')V_j(s_0,t')\,dt' .
$$
The Neumann expansion of $V_j(s)$ around $s_0$ uses the
zero-Dirichlet radial resolvent at $s_0$ times $-s_0 u$,
of norm at most $|u|$ in the radial area norm. This is the
spectral theorem for the nonnegative angular Dirichlet Laplacian.
Use $w\int e^{-2t'}|V_j(s_0,t')|^2dt'=\operatorname{Im}t$.
Thus the value remainder costs at most
$E=\operatorname{Im}t\,\epsilon^5/(1-\epsilon)$ and its
$(1+u)\partial_u$ derivative at most
$E(1+\epsilon)(5-4\epsilon)/(\epsilon(1-\epsilon))$.
Use sums of these radii for differences, combining coefficients
before evaluation. For $W^*$ combine the derivative and value
polynomials first as well.

The [cubic verifier](verify_triples.py) checks
$$
 \begin{gathered}
 |A|\le1.2,\quad\operatorname{Re}\alpha\ge0.973,\quad
 |\operatorname{Im}\alpha|\le0.22,\quad |D_0|\ge0.9k,\quad
 \operatorname{Im}D_0\le0.76k,\\
 0.5\le\operatorname{Re}D_1/k\le0.74,\quad |D_1|\le1.03k,\quad
 \operatorname{Im}D_1\le0.76k,\\
 k|W^*|\le1.6,\quad k|U_0^*|\le1,\quad k|L_0|\le0.7 .
 \end{gathered}
$$
For $2\le j\le N$ it also verifies
$$
 \begin{gathered}
 0.71/k\le b_j\le0.45 j^2/k,\quad |L_j|\le2.75 b_j,\quad
 R_j^*\le1.09,\\
 |j-L_j|\le1.16\min(j,k),\qquad
 |U_j^*|\le\min(1.15j,1.21 b_j).
 \end{gathered}                                                    \tag{T13}
$$
The joint verifier checks $k b_j/j^2\ge0.17$ and $R_j^*\le0.69$
for $j=2,3$, and $1+\operatorname{Re}D_1\ge0.65k$.

Here are the extensions needed beyond $N$.
For $j\ge 7k$, $|D_j-j|\le k^2/(2j+2)$, and the same bound
applies to $s\partial_s D_j$ by the Wronskian. Thus
$b_j\ge0.973j-0.91k\ge0.83j$ by the real part bound
$\operatorname{Re}D_j\ge j$ and the above imaginary part estimates.
Also $|D_1+s\partial_sD_1|\le1.7 k$ by $W^*$.
For $j>N$, $|j-L_j|\le1.16k$,
$|U_j^*|\le j+k^2/(j+1)+1.7k\le1.30 b_j$.
Writing $L_j/j=X+iY$ gives
$1-0.74/14\le X\le1$ and $|Y|\le0.76/14$.
Consequently $R_j^*\le1.05$, using
$$
 \frac{X^2+(0.76/14)^2}{0.973X-0.22\cdot0.76/14}
$$
at $X=1$, since this function increases on that interval.
For $k\ge22$ use $0.998,0.053$ in place of $0.973,0.22$ by
the phase estimate in [the band proof](bands.md), giving $1.01$.
These bounds also imply the first two bounds on $b_j,|L_j|$
in (T13) in this tail. The stated bounds on $F_{0j},F_{00}$
now follow by (T8) and the triangle inequality, since the squared
difference in $G_{0j}$ is $L_0^2$.

### 5.2. The cubic convolution certificate

For $4\le n\le N$, enclose $L_j,U_j^*$ by complex disks with
integer centers and radii in units $1/S_0$, $S_0=10^8$.
For $U_i^*+U_j^*+U_n^*$ use the sum of the three radii enlarged
by the bound on $|W^*|$. For $L_n-L_i-L_j$ write its integer
center as $u+iv$ and radius as $r$. Squaring costs at most
$r(2(|u|+|v|)+r)$ in the squared scale. Thus the code encloses
$G_{ij}$ in units $1/(2S_0^2)$, rounding the modulus of its
center upward by integer square root plus one. Use downward
integers for $b_j$ in units $1/S_0$. Square and divide with
upward rounding, counting both orders for unequal indices.
This tests (T9) directly.

For $n>N$ let $2\le i\le j$, $i+j=n$. Then $j>7k$.
Writing $D_j=j+d_j$, we have
$$
 |L_n-L_i-L_j|\le |i-L_i|+|d_n|+|d_j|
             \le1.16\min(i,k)+k/7 .
$$
Here $1/14+1/28<1/7$. Also
$$
 |W^*|+|U_i^*|+|U_j^*|+|U_n^*|\le2.45 n .
$$
Indeed use $|U_l^*|\le l+k^2/(l+1)+1.7k$ for $l=j,n$
and $1.15i$ for the other term. The latter bound also holds
for $i>N$ by $i>14k$. Therefore $|G_{ij}|/n$ is bounded by
$$
 J_i=2.45+\frac{(1.16\min(i,h)+h/7)^2}{2N}.
$$
Use $b_j\ge0.415n$ and sum the two orders together. Up to $i=N$
the cost is bounded by $\sum_{i=2}^N J_i^2/(0.415N b_i)$.
For $i>N$ use $b_i\ge0.83N$ and at most $n/2$ terms, giving
the additional bound $J_N^2/(2\cdot0.415\cdot0.83 N)$.
The verifier checks the sum is below $2.32^2$ on each cell.

### 5.3. Bounds for the response profiles

For $k\ge22$ we may use the general row I estimates in
(E4) of the band proof. In the joint test we retain more detail
for $n\le\lceil4h\rceil$. Use
$S_n\le\min(0.77/k,1/(2n))$ and $M_n\le0.88/\sqrt{k b_n}$.
When $n\le l/2$, the same small-mode calculation there before
lower bounding $b_n$ gives
$$
 (U_n,Z_n)\le
 \frac{(0.843,0.85)+(0.694,0.98)(n^2-1)/l}{\sqrt{l b_n}} .
$$
Otherwise use the exponential estimate (E5), with $L=b_n/h$
using a lower endpoint of $b_n$ and the corresponding upper
and lower endpoints of $x=n/k$. In the additive error use
$k\sqrt{b_n/k}\ge\sqrt{l b_n}$. The derivation of (E5)
works for any $x>0$ with these data.

Below $k=22$ the [profile verifier](verify_profiles.py)
uses the same cells with $N'=\lceil4h\rceil$ and the preceding
Taylor procedure, starting instead at $N'+55$.
At the center evaluate the polynomial approximation for $V_j$
in $r=e^{-t}$ as the sum through degree index 90 of
$$
 r^j\sum_{a\ge0}\frac{(iw r^2/4)^a j!}{a!(a+j)!}
$$
divided by its value at one, for $1\le j\le N'$.
The last coefficient before normalization is below $10^{-42}$
in modulus and the subsequent ratio is below $0.015$.
The finite denominator modulus exceeds $0.99$. The absolute
coefficient sum is at most $e^{22}$ by the exponential series
and the central binomial bound. A first derivative costs at most
269 on the finite part and the tail remains geometric after
differentiation. Thus $10^{-20}$ added to each computed norm
more than covers the truncation error, including division by
$r$ for profiles vanishing at zero. The polynomial calculation
integrates the two squared real components against $r\,dr$.
For $S_n$ divide the mode by $r$ before integration. For the
derivative norm of $W_n$ take the ordinary $r$ derivative.

To extend to each whole cell, put
$E_j=\epsilon\sqrt{\operatorname{Im}D_j(s_0)}/(1-\epsilon)$.
The difference $G$ of the two profiles of order $j$ has zero
trace and solves the center equation with forcing
$-(s-s_0)e^{-2t} V_j(s)$. By the Neumann estimate above
and testing against $\bar G$,
$$
 \sqrt w\|e^{-t}G\|\le E_j,\qquad
 \|G'\|^2+j^2\|G\|^2\le E_j^2/2 .
$$
The latter follows by bounding the sum of the squared real
and imaginary energies by $E_j^2 w\|e^{-t}G\|^2$.
For the order-one contribution to $W_n$, use also
$\|(e^{-t}G)'\|^2=\int e^{-2t}(|G'|^2-|G|^2)\le\|G'\|^2$.
The [recorded ceilings](verify_profiles-output.txt) in thousandths
are the table in the joint verifier, grouped by $n=2$, $3$,
$4$ through $6$, then $7\le n\le h$ and $n>\max(6,h)$.
Both programs use the cell's right endpoint $h$ for grouping.
The table gives in particular $(Y_n,U_n,Z_n,M_n)\le
(2.20,1.07,1.15,1.07)$, and $(1.79,0.97,1.15,0.46)$
for $n\ge4$, as above 22.

For $x=n/k>4$ use $B_*=0.973x-0.91$ and
$$
 \begin{aligned}
 Y_n^2&\le x/(2B_*),\qquad U_n^2\le(x/2-0.36+3.71/x)/B_*,\\
 Z_n&\le(0.872+1/\sqrt{2x})/\sqrt{B_*},\qquad
 M_n\le0.98/(k\sqrt{B_*}).
 \end{aligned}
$$
Indeed $b_n/k\ge B_*$ by the same argument used for $j\ge7k$.
For $P=e^{-t}V_1$ the identity $P'=-s e^{-2t} V_0/D_0$
gives $\|P'\|^2/k\le0.94$. By Jensen as in the cylinder proof,
$\|V_n'\|^2/k\le x/2+0.75/x$ since
$\operatorname{Re}D_n/k\le x+1/(2x)$. Integrate the cross
term by parts using $P'(0)=-1-D_1$ and $P''=s e^{-2t}P-2P'$.
The remainder costs at most $2(1+2/(0.9k))/x<2.96/x$
after division by $k$, since $|V_n|\le e^{-nt}$.
This proves the derivative estimate. The others follow by
(Cyl2) with the bounds in §5.1. These decreasing bounds apply
at $x=4$ and at the lower endpoint of $n/k$ in each applicable
cell. At $x\ge14$ use $(0.75,0.76,0.40,0.06)$.
For the mean use $(0,1.94,1.94,0.98)$ from (Cyl7) adjusted
using §5.1. This completes the input to the joint test.

Run the following in order. Compare the first four profile rows
with the table in the last script. The [joint record](verify_joint-output.txt)
reports upper bounds in millionths, with mode zero denoting the
common tail estimate beyond $N$.

    python -I -B verify_triples.py
    python -I -B verify_profiles.py
    python -I -B verify_joint.py

## 6. From perimeter to a graph

We finish the proof of the theorem by converting the perimeter
bounds to (T6). Use §6 of the cylinder proof with initial Steiner
center, support function $H_s=1+d+\xi$, $D=2d+d^2$,
$\epsilon=d+\sqrt{3D/2}$ and $M=1+\epsilon$.
For $d\le0.001$ we have $\epsilon<0.056$ and
$\langle\xi^2\rangle\le D/3$.
Let $R$ be the initial radial function and $W=\langle(R-1)^2\rangle$.
Since $R\le H_s$ and $\langle H_s-R\rangle=d+W/2$ by area,
$$
 W\le d^2+D/3+2\epsilon(d+W/2),\qquad W\le0.83d .
$$
Consequently the first harmonic of $\log R$ is bounded by
$d+W(1+(1-\epsilon)^{-2})/2<1.9d$. The symmetric difference
with the unit disk has area at most $\pi(2+\epsilon)\sqrt W$.
Thus on $|p|\le6d$ the difference between the gradients of the
two potentials in the centering argument has Lipschitz constant
at most $2\pi(2+\epsilon)\sqrt W/(1-\epsilon-6d)^3<0.15\pi$.
Since $3.8+6\cdot0.15<6$, we can center within $6d$.

We improve the slope estimate by keeping the first Fourier
terms in the triangle test of that proof. For an absolute
support derivative $v$ use the triangle $\phi=(v-Mt)_+$ in
the corresponding direction. First $v\le0.36$ from the original
bound with $v\le M$. Now $|\phi_1|\ge\cos(0.18)\langle\phi\rangle$
by the length of its support. With $Y=\langle\phi^2\rangle$
Parseval gives
$$
 \begin{aligned}
 Y^2&\le D\left[Y-(2\cos^2(0.18)-1/2)\langle\phi\rangle^2\right],\\
 \frac{v^3}{6\pi M D}+(2\cos^2(0.18)-1/2)\frac{3v}{8\pi M}&\le1 .
 \end{aligned}
$$
Indeed the positive correction from $(n^2-1)^{-1}$ for
$|n|\ge2$ is at most $1.5\langle\phi\rangle^2$, while Parseval
omits the mean and both first harmonics. For the two deficit caps
$0.0008,0.001$, respectively, put $m=1-\epsilon-6d$.
At $v=\delta m-6d$ the second left side exceeds $1.017,1.010$
respectively at the caps, and increases for smaller $d$.
The one-sided derivatives obey the same bound. Thus after
centering the logarithmic slope is at most $\delta$, since it
is at most $(v+6d)/m$ with the supremal support derivative $v$.

By the perimeter estimate in §4 of the band proof,
$$
 \sigma^2\le d\left(\frac m{1+\sqrt{1+\delta^2}}-
                    \frac{(2-m)^2}{4(1+m)}\right)^{-1}.
$$
This gives $\sigma<0.0503,0.0569$ respectively.
The radial bounds $m\le e^h\le2-m$ imply $\|h\|_\infty\le
-\log m<0.057,0.065$ respectively. The disjoint intervals of §4.2
also give $\rho-\arctan\rho\le\pi\sigma^2$ by convexity of
$t-\arctan t$ for $t\ge0$, applied to the two absolute extremes.
At $0.297$ and $0.320$ the left side exceeds $\pi s_*^2$
for the respective rows. This gives (T6).

For $k<4.69$ use the comparison through 26. Above $67.5$ use
(OT1) since $67.5^2>4500$. The first two claims follow.
Finally suppose $\omega\ge1100$ and $k\le67.5$. We have $k>33$,
so $d\le0.001$ is already covered. If $d>0.001$ and $k\le40$,
then $\omega d>1.1$. If $40\le k\le67.5$ then $\omega d>1.6$.
Both suffice by (OT2). This proves the theorem.
