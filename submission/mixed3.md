# A frequency-dependent perimeter constraint and a four-direction estimate

Zongzheng Zhang, Tsinghua University  
Supplement for [PC-90962](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605)

**Theorem.** For any bounded convex open planar section $\Omega$ of
area $\pi$, let $Q_\Omega$ denote the integral of the solution of
$(-\Delta+iw)u=1$ with zero Dirichlet data, and $B$ the unit disk.
If $\Omega$ is not a disk then
$$
                  |Q_\Omega|<|Q_B| \qquad (0\le w\le26).
$$
The comparison through 22 is [proved separately](mixed2.md).
Here we keep the same notation, including $q_U=Q_U/\pi$,
$\delta=|q_B|$ and $D_\theta=\operatorname{Re}(e^{i\theta}(q_B-q_\Omega))$.
The argument addresses all mixtures of low and high modes,
including resonant modes of unrelated phases. It leaves the full
frequency comparison open.

## 1. The first nonlinear interaction

Use the centered Riemann map of the preceding comparison.
In particular $p_n=n|a_n|^2$, $\mu=\sum_{n\ge3}p_n=1-a^2$.
At equality of the moduli the [perimeter estimate](contact.md)
gives $r=P/(2\pi)<1.04$, hence $0<\mu<0.162$.
In fact if $22\le u\le w\le26$ the same result gives
$$
    r<r_*=1+\eta,\qquad \eta=0.182/\sqrt u .
$$
So the estimate (B9) improves to
$$
   p_3/\mu\ge f_u(\mu)=4-4r_*(r_*-\sqrt{1-\mu})/\mu .          \tag{B18}
$$
The derivation in (B9) works verbatim because
$(1+a^2)/(2a)<1.004<r_*$ for $0.91543<a\le1$.
In particular $f_u$ is increasing. This constraint will be used
at every mass scale where the low-degree interactions approach
the limit of the test.

In §1 of the preceding comparison the error after keeping the signed
cubic terms involves the coefficients $y_j$ of $T=gS$. The leading
coefficient is $y_5=x_3^2$, depending only on the first nonconstant
coefficient of the derivative. Give it its own Young parameter
$$
        e_5=0.215,\qquad e_j=e=0.31\quad(j\ge6).
$$
Keep $J=16$. In (B10) change precisely the following terms.
$$
 \begin{aligned}
 E_n&={\bf1}_{n\le J}\,2n I_n^2
          \sum_{j=5}^{n-2}\frac{n+1-j}{e_j I_j},\\
 D_{33}&=18\big((1+e_5)I_5-(1+e)I_7\big).
 \end{aligned}                                                    \tag{B19}
$$
Indeed the $j$-th square in the proof now carries $1/(e_j I_j)$
and charges $e_j I_j|y_j|^2$. The change left over in the Hardy
estimate is exactly $(e_5-e)I_5|x_3|^4$ before the factor of two.
This gives (B19) since $|x_3|^2=3p_3/(1-\mu)$.
No other entries change. In particular one must also charge the
larger $E_n$ cost for every $7\le n\le16$.

Use (B11)–(B13) with these changes, $\tau_3=13/10$ in (B5) and
$\tau_n=1$ otherwise. The common trial is still
$\psi=d(t)\operatorname{Re} S+\mu c(t)$. In increasing degree use
$$
 \begin{aligned}
 10^4d&=(-270,-929,4000,-4681,2395,-515),\\
 10^4c&=(65,640,-3410,4860,-2885,730).
 \end{aligned}
$$
Both coefficient sums are zero.

## 2. Angular implications at equality of moduli

On each block $[u,v_0]$ of length $1/8$ put
$\theta_*=-\arg q_B((u+v_0)/2)$,
$\epsilon=(v_0-u)/(2u)<0.003$, and $\theta_U=-\arg q_U$ at the
current frequency. With $\theta=\theta_*+\alpha$ and
$s=\beta\delta(v_0)/0.162$, our four tests are
$$
 D_\theta+s\mu\ge10^{-6}\mu .
$$
The last three columns are parameters for the estimates below.
$$
 \begin{array}{r|rrrr}
 \alpha&\beta&K&\kappa&\sigma\\ \hline
 -0.400&0.044&0.930&0.866&3.00\\
 -0.150&0.0054&0.870&0.760&3.00\\
 -0.026&0&0.840&0.710&3.28\\
  0.080&0&0.840&0.710&3.55
 \end{array}
$$
As in §4 of [the three-direction comparison](mixedband.md),
at equality of moduli
$$
 |\theta_B-\theta_*|\le\epsilon,\qquad
 \arcsin(u\delta(u))\le\theta_\Omega\le\arctan(v_0/5.78).
$$
In particular the verifier establishes
$0<\theta_*-0.4<\arcsin(u\delta(u))$ and
$\arctan(v_0/5.78)+\epsilon<\theta_*+0.16$.

Suppose $0<\theta<\theta_\Omega\le\theta_B-\gamma$ with
$\alpha<0$. Comparison of cosines gives
$$
 D_\theta\le-2\delta(w)\sin(\gamma/2)
                         \sin(-\alpha-\gamma/2-\epsilon)
$$
for the parameters below. This contradicts
$D_\theta>-\beta\delta(w)$ if the product with factor two is
above $\beta$. The verifier checks this first with
$(\alpha,\gamma)=(-0.4,0.14)$, then with $(-0.15,0.045)$.
Indeed after the first step
$\theta_\Omega>\theta_B-0.14>\theta_*-0.15$, so the second
step is applicable. It follows that the midpoint of
$\theta_B,\theta_\Omega$ lies between the last two trial directions,
since $0.045/2+\epsilon<0.026$. Both projections are positive by
the two tests with $\beta=0$. Their positive linear combinations
give a positive projection at the midpoint, which is impossible at
equality of moduli. Continuity from 22 suffices to finish the argument
once the tests are established.

## 3. The diagonal and the infinite sums

For each mass interval with left endpoint $z$, put
$\lambda=0$ when $z<0.095$. Otherwise take a nonnegative downward
rounding of $0.08\max(0,z-\sigma\eta)$ at scale $10^9$.
Use the diagonal
$$
      \widetilde h_n=h_n+s+\lambda(f_u(z)-{\bf1}_{n=3}),
$$
omitting the last term whenever $\lambda=0$. As in §3 of the
preceding comparison, the last term contributes a nonpositive
total by (B18). The verifier uses all of the following endpoints,
divided by 1000.
$$
 \begin{gathered}
 0,25,50,70,85,95,100,104,108,112,115,118,\\
 120,122,124,125,126,\ldots,148,\ 150,152,\ldots,162 .
 \end{gathered}
$$

Take $M=42$, $N=192$. The verifier checks (B14) using the values of
$K$ above, so that $4ijL|Z_{ijL}|\le K^2+3\cdot 2^{-L}<\kappa$
for the two nonconstant weights, $i,j\ge3$, $L\ge M+4$.
In (B15) use the modified bounds
$$
 \begin{aligned}
 q_{3n}&\le\kappa(5/52+3/(26(M+4))),\\
 q_{mn}&\le\kappa(1/8+3/(20(M+4)))\quad(4\le m\le n),
 \end{aligned}
$$
for $n>M$. These follow by inserting $13/10$ in the derivation of
(B6). Keep $|G_{mn}|\le\kappa/2$.

On $[0,1]$ we have $\max(|d|,|c|)<0.05$,
$|d'|\le0.006+0.17(1-t)$ and $|c'|<0.065$, verified in the
degree-32 Bernstein basis. For $n>N$ retain (B16) unchanged.
Indeed the bound for $2n\int t^{n-1}|(d+\mu c)V|$ now has numerator
$0.012+0.34/(n+2)+2\mu\cdot0.065$ over $n+1$. Thus the total
cost before the gradient term is less than $0.8/(n+1)$ by the
same estimates there. For the gradient cost use
$$
 \frac{2(2+e+1/e)}{0.838}
 \left(0.006^2+\frac{2\cdot0.006\cdot0.17}{n+2}
                 +\frac{2\cdot0.17^2}{(n+2)(n+3)}\right)<0.0015.
$$

## 4. Uniform verification

The [verifier](verify_mixed3.py) implements exactly the
mass interpolation and signed numerator arithmetic of §5 of
[the preceding comparison](mixed2.md). The product terms have
degree two in $\mu$, and the polynomial part of the diagonal has
degree three. Frequency interpolation uses the five equally spaced
nodes of a closed block, with the direction and the additive shift
held fixed. The following bounds justify the same $10^{-6}$
allowance in this larger range.

On a disk of radius seven around a frequency in $[22,26]$,
$15\le|\xi|\le33$. Thus the radial resolvent estimate used there
gives $\|v_\pm\|_\infty\le1+33/\sqrt2<25$ on the complex disks.
The trial bounds in §3 give analytically continued weights bounded in modulus
by $25+33(1+0.162)\cdot0.05<27$. Consequently the same common
bound 1000 holds on every interpolated scalar, including mixed
Bernstein products. Indeed $|L_n|\le 2(1+25^2)/15$, the kernel
costs are bounded as before using 31, and $|q_{mn}^{\rm pol}|$
is at most $(13/10)^2 31^2/4$. The additional integrals in
(B11) use $|V|\le25$ and the trial bounds in §3.

The normalized Bessel series used at real nodes have terms
$(s/4)^i j!/(i!(i+j)!)$ with $s=iw$ and $j=0,2$.
For the disk response and denominator use degrees through 32.
For the radial numerator use degrees through 16 in $t$.
The respective errors are bounded by
$$
     2\cdot7^{33}/(33!)^2<10^{-40},\qquad
     2\cdot7^{17}/(17!)^2<10^{-10}
$$
by the ratio test, since $w/4\le7$. The denominator modulus exceeds
one at the nodes as verified. With $|v|\le1$ at real nodes and the
trial bounds of §3, all weights have absolute value below three.
Thus the same product estimates as in the preceding comparison
justify $10^{-8}$ for the node error, and the total after
interpolation is bounded by
$1000\cdot56^{-5}\cdot4!/4^5+20\cdot10^{-8}<10^{-6}$.

Finally use (B17) unchanged with the present $\widetilde h_n$.
All constants in the infinite-output estimate of §6 there are
unchanged, since $N=192$, $N/2+1>M$, and the bound on the cubic
numerators for $n>M$ is still $\kappa/2$. The program checks the
positive gaps for each output up to $N$, the common gap beyond
$N$, and the infinite-output reserve $0.0015$. The resulting
four lower bounds prove the assertion of §2.

For reproduction with assertions enabled and python-flint 0.9.0 use

~~~sh
python -I -B verify_mixed3.py
~~~

See the [recorded run](verify_mixed3-output.txt).
