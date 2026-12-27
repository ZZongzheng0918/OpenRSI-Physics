# A two-point estimate for the distance measure

Zongzheng Zhang, Tsinghua University  
Further bounds for [PC-90962](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605)

Let $\Omega$ be a bounded convex open section of area $\pi$, $B$ the unit disk, $Q_\Omega$ the integral of the zero-trace solution to $(-\Delta+i\omega)u=1$, $k=\sqrt{\omega}$ and $d=P(\Omega)/(2\pi)-1$.

**Theorem.** For any such section,
$$
             \omega d\ge 45/8 \quad\Longrightarrow\quad
                        |Q_\Omega|<|Q_B|.                          \tag{OP1}
$$
For $k\ge K$ the threshold $45/8$ can be replaced by $D$ in each column.
$$
\begin{array}{c|rrrrrrrrrrr}
 K&30&40&48&64&96&128&200&400&800&4000&18000\\ \hline
 D&4&2.8&2.4&2&1.75&1.51&1.4&1.3&1.25&1.2&1
\end{array}
$$
In particular every convex nondisk satisfies strict comparison for $\omega\ge500000000$. Indeed in this range $k\ge18000$, and either $d\le2\cdot10^{-9}$, covered by [the radial extension estimate](sharper.md), or $\omega d>1$. The comparison for arbitrary convex nondisks at all frequencies remains open.

The main change from [the earlier inverse-frequency estimate](innerband.md) is to measure the probability that **two** points on specified inner layers are close. Their two angular variables can be integrated separately. This also lets us retain the sign of the two oscillating factors in the real resolvent estimate.

## 1. Reduction and phase

Write $r=1+d$, $\delta=r^2-1$, $z=k e^{i\pi/4}$, $F=z^2Q_\Omega/\pi$ and denote the disk value by $F_B$. By (IB1) of [the earlier estimate](innerband.md) we can assume $kd<0.225$. For (OP1) this implies $k>25$. We work with $k\ge K\ge25$ and an upper bound $d_*$ for $d$, initially $0.225/K$. We prove the estimates first for polygons, using the notation and polygon approximation of that note.

Let $h$ be distance to the wall, $\mu=-\Delta h$, $R_s=(-\Delta_D+s)^{-1}$ with Dirichlet boundary condition, and $e=e^{-zh}$. From (IB3),
$$
 \begin{aligned}
 F&=1-\frac{2r}{z}+\frac1{\pi z}\int e^2\,d\mu
                  +\frac1\pi\langle e\mu,R_{ik^2}(e\mu)\rangle,\\
 |F-(1-2r/z)|&\le2\sqrt2(r/k)^2 .
 \end{aligned}                                                    \tag{OP2}
$$
The pairing is bilinear. Write $\phi=\arg F$. Then $0\le\phi\le f/(1-f)$ by the spectral representation and (OP2), where $f=\sqrt2 r/k+2\sqrt2(r/k)^2$. Use the following bounds for $\phi/2$ and the two moments defined in Section 4.
$$
\begin{array}{c|ccc}
 K&\beta&j_0&j_1\\\hline
 25\le K<128&0.033&0.203&0.139\\
 128\le K<4000&0.006&0.197&0.134\\
 K\ge4000&0.0005&0.194&0.132
\end{array}                                                       \tag{OP3}
$$

We need a slightly sharper disk bound. Use $W=zI_1(z)/I_0(z)-z+1/2$ and $|W|\le0.225/k$ for $k\ge7.5$ as in (IB2). For $E=W+1/(8z)$ the same Riccati equation gives
$$
 kE'=-(2z-1+W)E+\frac{W-2}{8z}.
$$
On $k\ge14$ the radial differential inequality has supersolution $0.22/k^2$ since
$0.22(\sqrt2-3/k-0.225/k^2)>(2+0.225/k)/8$.
The excess of $|E|$ over this bound decays at rate at least $1.33$, with initial excess at most $0.35/14$. Thus $|E|\le0.225/k^2$ for $k\ge25$. Now
$$
 F_B=(1-1/z)^2+\frac1{4z^3}-\frac{2E}{z^2}.
$$
The sine of the argument of the first term is between zero and $2/k$. Projecting onto that argument bounds the loss from the second term by $(1+2/k)/(4\sqrt2 k^3)$. Therefore
$$
 |F_B|\ge1-\frac{\sqrt2}{k}+\frac1{k^2}
           -\frac{0.177(1+2/k)+0.45/k}{k^3}.                      \tag{OP4}
$$

## 2. The linear correction

For $0\le l\le H<1/(2r)$ write $p(l)$ for the perimeter of $\{h>l\}$ divided by $2\pi$ and $a(l)$ for its area divided by $\pi$. By Section 2 of the earlier estimate, $p$ is concave, $p(l)^2-a(l)\le\delta$, and $1\le q(l)=-p'(l)\le p(l)^2/a(l)$ almost everywhere. Since $p(l)\le r-l$ we have $a(l)\ge1-2rl+l^2$, hence
$$
        0\le q(l)-1\le\epsilon=\frac{\delta}{1-2rH+H^2}.
$$
Here $q$ is taken nondecreasing. The image of $\mu$ under $h$ is $-2\pi\,dp$, with total mass $2\pi r$.

Replacing the image measure in the linear correction of (OP2) by $2\pi\,dl$ over the whole positive half-line gives $1/z^2$. On $[0,H)$ the difference has density $2\pi(q-1)$. Write $q(l)-1$ as the cumulative mass of a positive measure $\nu$ of mass at most $\epsilon$, allowing an initial atom. The correction from this difference equals
$$
             \frac1{z^2}\int_{[0,H)}(e^{-2zl}-e^{-2zH})\,d\nu(l).
$$
The projection of $-i e^{-2zl}$ onto $\phi$ is $-e^{-\sqrt2 kl}\sin(\sqrt2 kl+\phi)$, at most $e^{-\pi+\phi}<0.05$. Also
$$
             1-2r/z+1/z^2=(1-r/z)^2+i\delta/k^2 .
$$
Bounding the two tails at $H$ separately, we obtain
$$
 \operatorname{Re}\left[e^{-i\phi}
    \left(1-2r/z+\frac1{\pi z}\int e^2\,d\mu\right)\right]
 \le 1-\frac{\sqrt2 r}{k}
  +\frac{1+1.07\delta+\epsilon/20+
                 (2rk+\sqrt2+\epsilon)e^{-\sqrt2 kH}}{k^2}.          \tag{OP5}
$$

## 3. Close pairs from two inner layers

Choose coordinates in which the outer support function $H_0$ has no first harmonics. Write $H_l$ for the support of the closed inner body at distance $l$. Put
$$
 R=1-H-\sqrt{3\delta/2},\qquad
 S=\sqrt{4\delta/3+2(\epsilon H)^2}.
$$
In the cases used below $R>0$. With normalized angular measure $d\theta/(2\pi)$,
$$
                      H_l\ge R,\qquad \|H_l'\|_2\le S.             \tag{OP6}
$$
Indeed the original body contains the centered disk of radius $r-\sqrt{3\delta/2}$ by the support-function estimate of [Section 2](innerband.md). The nonnegative difference $H_0-l-H_l$ has mean $r-l-p(l)\le\epsilon l$, so the first Fourier coefficient of $H_l$ has modulus at most $\epsilon l$. For all higher harmonics Parseval and the support area identity give
$\sum_{|n|\ge2}(n^2-1)|(H_l)_n|^2=p(l)^2-a(l)\le\delta$.
This proves (OP6).

At almost every level $l<H$, the disintegration of $\mu/(2\pi)$ with respect to $dl$ is a measure $M_l$. By the segment calculation in [the earlier estimate](innerband.md), each vertex of exterior angle $\alpha$ carries weight $2\tan(\alpha/2)/(2\pi)$. Thus $M_l=N_l+E_l$, where $N_l$ assigns $\alpha/(2\pi)$ at that vertex, and $E_l\ge0$ has mass at most $\epsilon$. The probability $N_l$ is the law of the support point
$$
 X_l(\theta)=H_l(\theta)n_\theta+H_l'(\theta)t_\theta
$$
for uniform $\theta$, with $n_\theta=(\cos\theta,\sin\theta)$ and $t_\theta$ its positive unit tangent. Directions normal to edges have measure zero.

Fix $b<R$. For two such levels $l,l'$ and $0\le w\le b$, we claim
$$
 (M_l\otimes M_{l'})\{|x-y|\le w\}\le
         A w+B_*,\qquad
 A=\frac1{\pi R\sqrt{1-(b/(2R))^2}},\qquad
 B_*=\frac{2S}{\pi R}+\epsilon+\epsilon^2.                            \tag{OP7}
$$
First sample $x=X_l(\theta),y=X_{l'}(\psi)$ with independent uniform angles. Consider the orientation $0\le\Delta=\psi-\theta\le\pi$ modulo $2\pi$. Projection onto the tangent of the midpoint angle gives
$$
 w\ge 2R\sin(\Delta/2)+(H_{l'}'(\psi)-H_l'(\theta))\cos(\Delta/2)
$$
whenever $|x-y|\le w$. Put $\Delta_0=2\arcsin(w/(2R))$. If $\Delta>\Delta_0$, concavity of sine gives
$$
 R(\Delta-\Delta_0)\le H_l'(\theta)-H_{l'}'(\psi).
$$
The antipodal endpoint cannot occur. At least one of $H_l'(\theta)$ and $-H_{l'}'(\psi)$ must be at least $R(\Delta-\Delta_0)/2$. For fixed $\theta$ the first alternative allows length at most $2(H_l'(\theta))_+/R$ in $\psi$ above the threshold angle. For fixed $\psi$ the second allows length at most $2(-H_{l'}'(\psi))_+/R$ in $\theta$. The reverse orientation gives the other two signs. Altogether the probability is at most
$$
                 \Delta_0/\pi+
                 \frac{\|H_l'\|_1+\|H_{l'}'\|_1}{\pi R}
                 \le Aw+\frac{2S}{\pi R}.
$$
For either mixed term fix the point sampled from the extra measure. The other point must have a normal $n$ with $x_{\rm fixed}\cdot n\ge R-b>0$, so its probability under uniform normals is at most $1/2$. The two mixed terms and the extra-extra term therefore cost at most $\epsilon+\epsilon^2$. This proves (OP7). Independently $|x-y|\ge|l-l'|$ since $h$ is 1-Lipschitz.

**Removing common low harmonics.** We will use a refinement in the last row only. For an integer $n\ge1$ let $U$ be the sum of modes $2\le |j|\le n$ of $H_0$. In (OP7) one may replace $R,S$ by
$$
 \begin{aligned}
 R_n&=R-\sqrt{\delta\sum_{j=2}^n\frac{2j^4}{j^2-1}},\\
 S_n&=\sqrt{\frac{(n+1)^2}{(n+1)^2-1}\delta
                          +2(\epsilon H)^2\sum_{j=1}^n j^2}
 \end{aligned}
$$
provided $b<R_n$. Indeed $R-R_n$ bounds $\|U''\|_\infty$ by Cauchy–Schwarz on the outer support coefficients. In the midpoint projection, split $H_l'=U'+(H_l-U)'$ on each layer. The common part costs at most $(R-R_n)\Delta\cos(\Delta/2)\le 2(R-R_n)\sin(\Delta/2)$, absorbed by replacing $R$ by $R_n$. Each remaining derivative has normalized $L^2$ norm at most $S_n$. For $1\le |j|\le n$ the coefficient of $H_l-U$ is bounded in modulus by $\epsilon l$ using the same nonnegative support difference as before. For higher modes apply Parseval with $j^2/(j^2-1)\le(n+1)^2/((n+1)^2-1)$. The remainder of the argument is unchanged. The original estimate is $n=1$.

## 4. The real kernel and its two moments

Set $t=kh(x)/\sqrt2$, $s=kh(y)/\sqrt2$ within this section. Put
$$
 g(t)=e^{-t}\cos(t+\pi/8+\phi/2),\qquad
 G(t,s)=g_+(t)g_+(s)+g_-(t)g_-(s),
$$
where $g_+,g_-$ are the nonnegative positive and negative parts. The eigenvalue inequality in (IB9), before the last symmetrization, gives
$$
 \operatorname{Re}\left(e^{-i\phi}\langle e\mu,R_{ik^2}(e\mu)\rangle\right)
                 \le\sqrt2\langle g\mu,R_{k^2}(g\mu)\rangle .
$$
The kernel on the right is positive, so we may discard opposite-sign products. Define
$$
 \mathcal K(u)=\int_0^\infty e^{-u\cosh v}\,dv,\qquad
 H_{t,s}(u)=\mathcal K(u)-\mathcal K(u+2\sqrt2\min(t,s)).
$$
By reflection in a supporting line closest to the point of smaller height, the real kernel at $(x,y)$ is at most $H_{t,s}(k|x-y|)/(2\pi)$. This is the half-plane comparison of [Section 4](innerband.md) with the choice allowed at either point.

For precision, on polygons this comparison holds also as a kernel bound on the line measures. On rectangles of Borel sets take the pairing of the real resolvent between the two corresponding restrictions of $\mu$. These values are nonnegative and bounded by the integrals of the free kernel against $\mu\otimes\mu$, by the weak comparison and trace argument there. The latter is a finite measure by local logarithmic integrability on the segments. The rectangle pairings thus give a linear functional on rectangle step functions bounded by their norm in $L^1$ of that finite measure, using a disjoint rectangular refinement. By density the functional is represented by a density between zero and one. The same argument comparing on rectangles with each edge half-plane gives all the half-plane upper bounds simultaneously almost everywhere, since the edge list is finite. Bounded loads can also be approximated by simple functions in the line trace pairing. This justifies choosing the reflecting line after fixing the pair.

Write $a=\sqrt2|t-s|$ and define
$$
   M_j(t,s)=\int_a^\infty u^j(-H_{t,s}'(u))\,du,\qquad
   J_j=\int_0^\infty\int_0^\infty G(t,s)M_j(t,s)\,dt\,ds
            \quad (j=0,1).
$$
The bounds $J_0\le j_0$, $J_1\le j_1$ of (OP3) are proved in Section 5. The derivative has the indicated sign by the integral representation. For $h(x),h(y)<H$, integrate the kernel by layers. Below $a$ the ball probability vanishes. From $a$ to $kb$ apply (OP7) at radius $u/k$, and above $kb$ use total mass at most $(1+\epsilon)^2$. The resulting bound on the double layer integral of $H_{t,s}(k|x-y|)$ is
$$
            B_* M_0(t,s)+A M_1(t,s)/k+(1+\epsilon)^2\mathcal K(kb).
$$
The diagonal $t=s$ has two-dimensional measure zero. Each differential $d\mu$ disintegrates as $2\pi\sqrt2\,dM_l\,dt/k$ in the shallow region. Also $\iint G\le1$.

When at least one height is at least $H$, write $u=k|x-y|$. Then
$G(t,s)\le e^{-t-s}\le e^{-\sqrt2 kH+u/\sqrt2}$.
The function $\mathcal K(u)e^{u/\sqrt2}$ is decreasing and has integral at most $\pi/[2(1-1/\sqrt2)]$, by integrating first in $u$ and using $\int_0^\infty(\cosh v)^{-1}dv=\pi/2$. Thus the global ball bound $\mu(B(x,w))\le2\pi w$ from (IB7) bounds its integral in $y$ by $2\pi/k$ times that one-dimensional integral. Using total mass $2\pi r$ for $x$ and $2\sqrt2\pi/[2(1-1/\sqrt2)]<16$ gives
$$
 \begin{aligned}
 \frac{k^2}{\pi}\operatorname{Re}
    \left(e^{-i\phi}\langle e\mu,R_{ik^2}(e\mu)\rangle\right)
  &\le4\sqrt2\left(B_* j_0+\frac{A j_1}{k}
                       +(1+\epsilon)^2\mathcal K(kb)\right)\\
  &\quad+16rk e^{-\sqrt2 kH}.
 \end{aligned}                                                     \tag{OP8}
$$

## 5. Certification of the moments

The [verification program](verify_outer2.py) uses only integer and rational arithmetic. Here we describe its continuous-integral bounds. For $c=\cosh v$, let $m=\min(t,s)$ and $u=|t-s|$. Direct integration gives
$$
 \begin{aligned}
 M_0(t,s)&=\int_0^\infty e^{-\sqrt2 cu}(1-e^{-2\sqrt2 cm})\,dv,\\
 M_1(t,s)&=\int_0^\infty e^{-\sqrt2 cu}(1-e^{-2\sqrt2 cm})
                               (\sqrt2 u+1/c)\,dv .
 \end{aligned}
$$
Restrict $t,s\le10$ and $v\le9$. For $t>10$ or $s>10$, use $G\le e^{-t-s}$, dropping the exponential of the other variable. Integrating in that variable over both directions gives bounds $\pi/\sqrt2$ and $2\sqrt2$ respectively by the preceding formulas, dropping the reflection factor $1-e^{-2\sqrt2 cm}$. Hence the tails are at most $\sqrt2\pi e^{-10}$ and $4\sqrt2 e^{-10}$. For $v>9$, integrate over $m,u\ge0$ with multiplicity two and $G\le e^{-2m}$. Since $c\ge e^v/2$, the respective tails are bounded by $\sqrt2 e^{-9}$ and $2\sqrt2 e^{-18}$.

Use a time mesh of length $h_*=1/320$. On the $i$th cell let $g_i$ be an upper bound on one of $g_+,g_-$. Use the exponential at the left endpoint and the cosine at the midpoint with phase $\pi/8+\beta/2$, enlarged in either sign by $h_*/2+\beta/2$ and the rounding allowance for $\pi/8$. This follows from the unit Lipschitz bound. The cosine Taylor polynomial through degree 68 has error at most $11^{69}/69!<10^{-15}$. All terms use directed rounding.

On a $v$ cell of length $1/80$ take lower and upper bounds $c_0,c_1$ for $\cosh v$, and set $\alpha=\sqrt2 c_0$. Use the smaller parameter for $e^{-\alpha u}$ and the larger in the reflection factor. Integrate first on $t\le s$ and double. For $t$ in cell $i$ the reflection factor is bounded by
$$
                 p_i=1-e^{-2\sqrt2 c_1(i+1)h_*}.
$$
Set $q=e^{-\alpha h_*}$ and write $h=h_*$ for the next formulas. Define
$$
 \begin{aligned}
 A_0&=(1-q)/\alpha,\qquad A_1=(1-(1+\alpha h)q)/\alpha^2,\\
 E_0&=h/\alpha-(1-q)/\alpha^2,\\
 E_1&=h/\alpha^2-(2-(2+\alpha h)q)/\alpha^3 .
 \end{aligned}
$$
Here $A_j$ integrates $u^j e^{-\alpha u}$ over $[0,h]$, and $E_j$ includes an extra factor $h-u$ for a diagonal cell. For two distinct cells $i<l$ put $n=l-i-1$. Their integrals in $dt\,ds$ are $q^n A_0^2$ and $q^n(2A_0A_1+nh A_0^2)$ by writing $s-t=nh$ plus two cell offsets. In particular define
$$
       z_i=\sum_{l>i}g_l q^{l-i-1},\qquad
       w_i=\sum_{l>i}(l-i-1)g_l q^{l-i-1}.
$$
These are bounded by backward recurrence from the last cell, rounding up at each step. The two sums over the triangle for this sign are
$$
 \begin{aligned}
 V_0&=\sum_i p_i g_i(g_iE_0+z_i A_0^2),\\
 V_1&=\sum_i p_i g_i(g_iE_1+2z_i A_0 A_1+w_i h A_0^2).
 \end{aligned}
$$
Add the two signs. The contributions to $J_0,J_1$ from this $v$ cell are bounded by $2/80$ times $V_0$ and $\sqrt2 V_1+V_0/c_0$, respectively. In the verifier $\alpha$ is rounded down before integration, the parameter in $p_i$ up. For $A_j$ use the lower exponential bound and for $E_j$ the upper. The integer sums for $p_i g_i^2,p_i g_i z_i,p_i g_i w_i$ have scale $10^{45}$ before division. The [run record](verify_outer2-output.txt) gives the resulting upper bounds in millionths.

## 6. Finishing the comparison

Combine (OP4), (OP5), (OP8), and $\mathcal K(x)\le e^{-x}\sqrt{\pi/(2x)}$ from $\cosh v\ge1+v^2/2$. The result is
$$
     k^2(|F|-|F_B|)\le-\sqrt2 kd+L_2\sqrt d+L_1d+L_0/k ,
$$
with $R=R_n$, $S=S_n$ in (OP7). Here for $0<d\le d_*$, admissible coefficients are
$$
\begin{aligned}
 L_2&=\frac{8\sqrt2 j_0 S_n}{\pi R_n\sqrt d},\\
 L_1&=\frac{1.07\delta+\epsilon/20+4\sqrt2 j_0(\epsilon+\epsilon^2)}{d},\\
 L_0&=4\sqrt2 j_1 A+0.177(1+2/k)+0.45/k\\
    &\quad+k(18rk+\sqrt2+\epsilon)e^{-\sqrt2 kH}
        +4\sqrt2 k(1+\epsilon)^2\sqrt{\frac{\pi}{2kb}}e^{-kb}.
\end{aligned}
$$
All three coefficients may be evaluated at $d=d_*$ and $k=K$. Indeed $\delta/d$ and $\epsilon/d$ increase, $R$ decreases with $d$, and $KH,Kb>2$ ensure the exponential terms decrease with $k$.

For all rows except the last take $n=1$ and start with $d_*=0.225/K$. For $K=18000$ take $n=10$ and start with $d_*=1.2/K^2$ by the preceding row. For each entry $D$ of the last column, the verifier checks
$$
             (\sqrt2-L_1/K)D-L_0>L_2\sqrt D .
$$
Dividing by $D$ shows that strict comparison holds throughout the row whenever $k^2d\ge D$. Thus before testing the next entry, we may reduce $d_*$ to $\min(d_*,D/K^2)$.
$$
\begin{array}{r|rr|l}
 K& H& b & D \text{ in order}\\\hline
 25&0.290&0.350&5.625\\
 30&0.265&0.320&4.40,\ 4\\
 40&0.225&0.260&3.20,\ 2.8\\
 48&0.200&0.240&2.75,\ 2.4\\
 64&0.160&0.190&2.30,\ 2.02,\ 2\\
 96&0.120&0.135&1.92,\ 1.75\\
 128&0.095&0.110&1.66,\ 1.51\\
 200&0.065&0.075&1.52,\ 1.4\\
 400&0.037&0.041&1.37,\ 1.3\\
 800&0.020&0.022&1.30,\ 1.25\\
 4000&0.005&0.0055&1.22,\ 1.2\\
 18000&0.0015&0.002&1
\end{array}
$$
All bounds on the coefficients are uniform over polygons with the stated restrictions. As in [Section 5 of the earlier estimate](innerband.md), approximate an arbitrary convex closure by polygons of area $\pi$. The perimeter and the solution integrals converge. The displayed bound on $k^2(|F|-|F_B|)$ passes to the limit with a strict margin at the target, including $k^2 d=D$. If necessary increase $d_*$ slightly during approximation and then take its original value, since the comparisons and auxiliary tests are strict. This proves (OP1) and the subsequent thresholds.

Run the following command from this directory with Python 3.10 or newer and assertions enabled.

    python -I -B verify_outer2.py

The only local dependency of the verifier is [verify_stronger.py](verify_stronger.py) for the integer scale, rounding and exponential bounds. The rational bracket for $\pi$ is checked by the alternating series in Machin’s formula. The analytical reduction uses the previously verified estimates (IB1)–(IB3) and the universal cutoff also uses [the radial extension theorem](sharper.md).
