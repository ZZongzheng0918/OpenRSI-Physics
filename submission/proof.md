# Uniform stability of the circular pipe and a high-frequency inequality

Zongzheng Zhang, Tsinghua University  
Research note for [Physics Commons PC-90962](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90962)

**Abstract.** We prove strict optimality of the disk among all sufficiently near-circular convex sections, with one neighborhood for every forcing frequency. We also prove strict global optimality for all sufficiently high frequencies. An explicit weight in the quadratic deficit accounts for angular waves both longer and shorter than the oscillatory boundary layer. It leads to a sharp two-scale lower bound in terms of perimeter excess. The near-disk theorem uses an integer interval calculation on a bounded set of frequencies and modes. The global high-frequency result requires no computer check. The original comparison for arbitrary convex sections at intermediate frequencies remains open here.

## 1. Results

We study the question of Xinglang Zhang and Zhiqing Cui [1]. For a bounded open convex set $\Omega\subset\mathbb R^2$ of area $\pi$, write $B$ for the open unit disk and put
$$
 s=i\omega,\quad k=\sqrt\omega,\quad
 (-\Delta+s)u=1,\qquad u\in H^1_0(\Omega),\qquad Q_\Omega=\int_\Omega u .
$$
We include $\omega=0$ by continuity. Set
$$
 d=\frac{P(\Omega)}{2\pi}-1,\qquad
 G_\Omega(k)=1-\frac{|Q_\Omega|^2}{|Q_B|^2} .
$$
Here $P$ is perimeter. The flows are complex amplitudes. The quantity compared is the modulus after integration.

**Theorem 1.** There are absolute positive constants $d_0,c,C$ such that, for $d\le d_0$ and every $k\ge0$, centering at the centroid and writing the radial boundary as $1+f(\theta)$ gives
$$
 c\sum_{|m|\ge2}\frac{m^2|f_m|^2}{1+k+|m|}
 \ \le\ G_\Omega(k)\ \le\
 C\sum_{|m|\ge2}\frac{m^2|f_m|^2}{1+k+|m|}. \tag{1}
$$
We use $f_m=\langle f e^{-im\theta}\rangle$, with brackets denoting the angular average. In particular every nondisk in this neighborhood has strictly smaller flow amplitude. No smoothness of the convex boundary is assumed.

**Theorem 2.** There exist absolute $K,c>0$ such that for every $k\ge K$ and every such convex section with $d>0$,
$$
 G_\Omega(k)\ge c\min\left\{1,\frac{d}{1+k+d^{-1/2}}\right\}. \tag{2}
$$
For $0<d\le d_0$ the same bound holds for every $k\ge0$, and this dependence on $d,k$ is sharp up to constant factors along a sequence of smooth strictly convex sections with $d\downarrow0$.

The constants $K,d_0$ in these statements are not optimized or numerically specified. In particular the value $k=48$ below separates two methods for proving the sign of a second variation. It is not claimed as the global threshold $K$.

**Relation to the problem.** The proposers [1] excluded several regions, including $k d\ge18$. This leaves $k$ unbounded when $d\to0$. Equations (1) and (2) rule out such an escaping sequence even for varying, nonsmooth shapes. For arbitrary $k$ one still needs a comparison in a bounded regime away from the disk. The proof uses the distance comparison in [1] for sections of bounded perimeter, with details recalled below.

## 2. The frequency-dependent shape coefficient

Take $k>0$, $z=k e^{i\pi/4}$. For $j=0,1,\ldots$ put
$$
 v_j(r)=I_j(zr)/I_j(z),\qquad D_j=v_j'(1),\qquad
 q=\frac{I_1(z)}{zI_0(z)},\qquad A=\frac{\pi q^2}{Q_B}.
$$
Here $I_j$ is the modified Bessel function defined by the regular series
$I_j(z)=\sum_{l\ge0}(z/2)^{2l+j}/(l!(j+l)!)$. None of the denominators vanish. A zero of $I_j(z)$ would give a nonzero homogeneous Dirichlet solution on the disk, excluded by the energy identity. Also $\operatorname{Re}Q_B=\int_B|\nabla u|^2>0$. Direct differentiation of the series gives
$$
 \begin{aligned}
 u_B&=(1-v_0)/s,\quad u_B'(1)=-q,\quad u_B''(1)=q-1,\\
 Q_B&=\pi(1-2q)/s=\pi I_2(z)/(sI_0(z)),\\
 D_j&=j+\frac{i\omega}{D_{j+1}+j+1},\qquad
 q=(D_1+1)^{-1},\qquad A=(D_2+2)/(D_1+1).
 \end{aligned}\tag{3}
$$
All expressions involving $D_j,q,A$ have regular limits at zero, respectively $j,1/2,2$.

Let $g$ be a real mean-zero trigonometric polynomial. The boundary
$$
 R_\epsilon(\theta)=\sqrt{1-\epsilon^2\langle g^2\rangle}+\epsilon g(\theta)
$$
preserves the area. For each fixed $k$,
$$
 \frac{Q_{\Omega_\epsilon}}{Q_B}
 =1-2\epsilon^2 A\sum_{m\ne0}(D_{|m|}-D_1)|g_m|^2+O(\epsilon^3). \tag{4}
$$
Indeed write $u_B+\epsilon u_1+\epsilon^2 u_2$ with homogeneous Helmholtz corrections. The first has boundary data $qg$ at $r=1$, hence derivative $q\sum D_{|m|}g_m e^{im\theta}$. The second has data
$$
 -q\langle g^2\rangle/2-(q-1)g^2/2-g\partial_r u_1(1,\theta).
$$
Their extensions are finite sums of regular modes on a neighborhood of the closed disk. Taylor expansion leaves boundary data of order $\epsilon^3$ on the new domain. The error is bounded by this order throughout by subharmonicity of its squared modulus. The disk integral of a homogeneous correction equals $2\pi q$ times its constant boundary coefficient. The signed thin annulus contributes $\epsilon^2\pi q\langle g^2\rangle+O(\epsilon^3)$, from the boundary value of $u_1$ and slope of $u_B$. Combining gives (4), since $D_1=1/q-1$. At $k=0$ use $v_j=r^j$.

We prove the following uniform estimates, writing $X\asymp Y$ for positive upper and lower bounds on $X/Y$ by absolute constants. For all $m\ge2$ and $k\ge0$,
$$
 \operatorname{Re}\{A(D_m-D_1)\}\asymp |A(D_m-D_1)|
 \asymp\frac{m^2}{1+k+m}. \tag{5}
$$
The sign is substantive because both factors are complex. A separate argument in §5 will make the expansion uniform when the boundary profile and frequency vary together.

## 3. Analytic estimate for large frequency

Write $t=-\log r$, $V_j(t)=v_j(e^{-t})$ and $\lambda_j=\sqrt{j^2+i k^2}$ with positive real part $a_j$. Then
$$
 -V_j''+(j^2+i k^2e^{-2t})V_j=0,\qquad V_j(0)=1,\quad -V_j'(0)=D_j .
$$
For $j\ge1$, $V_j$ decays at infinity. Its squared modulus is a convex combination of $e^{-(2j+4n)t}$, $n\ge0$. To see this put $L=r\partial_r$, $y=I_j(zr)$, $p=|y|^2$. The equation $L^2y=(j^2+i k^2r^2)y$ gives
$$
 (L^3-4j^2L)p=4k^2r^2\operatorname{Im}(\bar y Ly),\qquad
 (L-2)(L^3-4j^2L)p=4k^4r^4p .
$$
By conjugation only powers $r^{2j+4n}$ occur. The ratio of successive coefficients at index $n\ge1$ is
$k^4/[16n(j+n)(j+2n)(j+2n-1)]$, which proves the claim. Thus $|V_j|\le e^{-jt}$. For $m\ge2$ the same expansion gives
$$
 \|e^t V_m\|_2\le\sqrt3\,\|e^{-t}V_m\|_2 \tag{6}
$$
by comparing each pair of integrals. Norms in this section use $dt$. Integration of the equation against $\overline V_j$ also yields
$$
 \operatorname{Re} D_j\ge j,\quad
 \operatorname{Im}D_j=k^2\|e^{-t}V_j\|_2^2,\quad
 |D_j-j|\le\frac{k^2}{2j+2} . \tag{7}
$$
The first bound follows by completing the square with $V_j'+j V_j$, the last from (3) and the first.

Assume $k\ge48$. Comparing $V_j$ with $E_j=e^{-\lambda_j t}$ by the Wronskian gives
$$
 |D_j-\lambda_j|\le k^2\int_0^\infty(1-e^{-2t})e^{-a_jt}\,dt
 =\frac{2k^2}{a_j(a_j+2)}\le4 .
$$
This gives $|D_1|\le1.09k$ and
$$
 |A-1|\le\frac{9+3/(\sqrt2 k)}{k-5}<0.211,\qquad |A|\le1.211, \tag{8}
$$
using $|\lambda_2-\lambda_1|=3/|\lambda_2+\lambda_1|$ and $a_j\ge k/\sqrt2$. For $m>2k$, $\operatorname{Re}(D_m-D_1)\ge m-1.09k>0.455m$ and $|D_m-D_1|\le m+k^2/(2m+2)+1.09k<1.68m$. The real part in (5) is at least $(0.455-0.211\cdot1.68)m>0.10m$, proving (5) in this case.

For $2\le m\le2k$ the Wronskian between the two exact modes gives
$$
 D_m-D_1=(m^2-1)\int_0^\infty V_m V_1\,dt . \tag{9}
$$
To estimate the integral, put $W_j=V_j-E_j$ and
$$
 \mathcal E_j^2=\int_0^\infty\left(|W_j'|^2+(j^2+k^2e^{-2t})|W_j|^2\right)dt .
$$
Its zero-boundary equation has forcing $i k^2(1-e^{-2t})E_j$. Testing against its conjugate, using the modulus of the form and Cauchy–Schwarz with weight $k^2e^{-2t}$, gives
$$
 \mathcal E_j\le\sqrt2 k\left(\int_0^\infty(e^t-e^{-t})^2 e^{-2a_j t}\,dt\right)^{1/2}
 =\frac{\sqrt2 k}{\sqrt{a_j(a_j^2-1)}}\le \frac{2.4}{\sqrt k}.
$$
Consequently $\|e^{-t}W_j\|_2\le 2.4 k^{-3/2}$. Also
$\|e^t E_1\|_2\le0.86/\sqrt k$ and, by (6),
$\|e^t V_m\|_2\le\sqrt3(2^{-1/4}+2.4/k)/\sqrt k\le1.55/\sqrt k$.
Expanding the difference as $W_1 V_m+E_1 W_m$ shows
$$
 \left|\int V_m V_1\,dt-\frac1{\lambda_m+\lambda_1}\right|
 \le\frac{2.4(1.55+0.86)}{k^2}<\frac{5.79}{k^2}.
$$
The sum $\Lambda=\lambda_m+\lambda_1$ has argument in $[0,\pi/4]$ and $\sqrt2 k\le|\Lambda|<3.05k$. Hence
$$
 \left|A\int V_m V_1\,dt-\frac1\Lambda\right|
 \le \frac{0.211+1.211(3.05)(5.79)/48}{|\Lambda|}
 <\frac{0.66}{|\Lambda|}.
$$
The real part is therefore at least $(1/\sqrt2-0.66)/|\Lambda|>0.04/|\Lambda|$, so (9) gives (5) also here. This proof for $k\ge48$ uses only analytic estimates.

## 4. Certified comparison for bounded frequencies

It remains to consider $0\le\omega\le2304$. The finite integer certificate [verify_hessian.py](verify_hessian.py) establishes throughout this interval that
$$
 |D_1|<51,\qquad \operatorname{Re} A>1/2,\qquad
 2|\operatorname{Im} A|<\operatorname{Re} A . \tag{10}
$$
It also verifies for $2\le m\le99$ that
$$
 2\operatorname{Re}(D_m-D_1)>|\operatorname{Im}(D_m-D_1)|. \tag{11}
$$
These imply strict positivity in (5) for these finitely many modes, hence the uniform bounds there by continuity and compactness. For $m\ge100$, (7) gives $|(D_m-D_1)-m|<63$. Thus
$$
 \operatorname{Re}\{A(D_m-D_1)\}\ge\operatorname{Re} A\,(m-1.5\cdot63).
$$
Continuity of $A$ on the compact interval also gives the upper bound in (5).

We detail the certificate so the finite check can be reproduced independently. Divide $[0,2304]$ into 9216 closed intervals of width $1/4$. At each midpoint $w$ start with the disk of center 160 and radius $w/322$ for $D_{160}$, using (7). Descend by (3). If the denominator has disk center $a+ib$ and radius $r$, the new radius before rounding can be taken as
$$
 \frac{wr}{a^2+b^2-r(|a|+|b|)} .
$$
This follows by subtracting reciprocals. Every denominator is verified positive. The program stores multiples of $10^{-15}$, rounding each new center coordinate down, the radius up, and adding two grid units to the radius for center rounding.

For $\omega$ within $\delta=1/8$ of $w$, applying the Wronskian to the two frequencies and (7) gives
$$
 |D_j(\omega)-D_j(w)|\le\delta\sqrt{Y_j(\omega)Y_j(w)},\qquad
 Y_j(\omega)=\int_0^\infty e^{-2t}|V_j(t;\omega)|^2\,dt .
$$
Here the frequency argument denotes $\omega$, so $Y_j(\omega)=\operatorname{Im}D_j(\omega)/\omega$ for $\omega>0$. We have $Y_j\le1/(2j+2)$. If $w>\delta$, bounding $\operatorname{Im}D_j(\omega)$ by $\operatorname{Im}D_j(w)$ plus the left side gives the additional bound
$$
 |D_j(\omega)-D_j(w)|\le
 \delta\,\operatorname{Im}D_j(w)/(w-\delta).
$$
Indeed the square of the left side, denoted $x^2$, satisfies
$x^2\le\delta^2 b(b+x)/(w(w-\delta))$ with $b=\operatorname{Im}D_j(w)$, whose positive root is the claimed bound. The program uses the smaller applicable upper bound to enlarge the disk at each mode. Finally it multiplies $(D_2+2)\overline{(D_1+1)}$ using an enclosing disk, then checks (10) and (11) by integers only. No interpolation of sampled signs is used.

## 5. A uniform error bound for Lipschitz graphs

For a real periodic $h$ write
$$
 N_k(h)=\sum_{m\in\mathbb Z}\frac{(1+m^2)|h_m|^2}{1+k+|m|},
 \qquad \delta_h=\|h\|_\infty+\|h'\|_\infty.
$$
Constants in estimates below are absolute. For area-preserving perturbations write $f=g+b$ with $\langle g\rangle=0$ and $b=\sqrt{1-\langle g^2\rangle}-1$. We will prove for all sufficiently small $\delta_g$, uniformly in $k$,
$$
 \frac{Q_\Omega}{Q_B}=1-2 A\sum_{m\ne0}(D_{|m|}-D_1)|g_m|^2
                         +O(\delta_g N_k(g)). \tag{12}
$$
Only a radial Lipschitz graph is required in this step.

**Extension of the boundary motion.** Choose a smooth cutoff $\chi(r)$ vanishing for $r\le1/2$ and equal to one near one. Choose a smooth compactly supported kernel $\varphi$ on the real line of integral one. Move a point radially by
$$
 H(r,\theta)=\chi(r)\int_{\mathbb R}\varphi(y) f(\theta+(1-r)y)\,dy .
$$
Write the map as $T=\operatorname{Id}+X$ with $X=H e_r$, and set $M=\nabla X$. We have $\|M\|_\infty\le C\delta_f$, so for small $\delta_f$ this is a bi-Lipschitz map onto the required section by strict radial increase. For any fixed $b_0>0$,
$$
 \int_B e^{-b_0 k(1-r)} |M|^2\,dx\le C_{b_0}N_k(f). \tag{13}
$$
Indeed the Fourier multipliers for $H,\partial_r H,\partial_\theta H$ are bounded by $C(1+|m|)/(1+|m|(1-r))^2$, since the kernel and its first moment have rapidly decreasing Fourier transforms. Parseval and integration in $1-r$ prove the estimate, using the smaller of the exponential and rational integral bounds. The cutoff keeps polar coordinate factors bounded.

**An energy expansion.** Write $J=\det(I+M)$ and $P=J(I+M)^{-1}(I+M)^{-T}$. Use bilinear forms, with no complex conjugation built into them,
$$
 a_f(y,v)=\int_B(P\nabla y\cdot\nabla v+s J yv).
$$
For $k\ge48$ let $y_f$ be the pullback of $1-su$ from $\Omega$ and use
$$
 \mathcal L_f(y)=a_f(y,y),\qquad y|_{\partial B}=1 .
$$
The solution is stationary for zero-trace variations. Testing against $y_f-1$ gives
$\mathcal L_f(y_f)=s\int_\Omega(1-su)$ and hence, at area $\pi$,
$$
 Q_\Omega=\pi/s-\mathcal L_f(y_f)/s^2 .
$$
For $k\le48$ instead take the pullback of $u$, with zero trace, and
$$
 \mathcal L_f(y)=a_f(y,y)-2\int_B Jy,\qquad Q_\Omega=-\mathcal L_f(y_f).
$$
Use the energy norm $\|v\|_k^2=\int_B(|\nabla v|^2+k^2|v|^2)$ on zero-trace functions. In either case $|a_f(v,\bar v)|\ge c\|v\|_k^2$ by the positive real gradient and positive imaginary mass terms, and the form is uniformly bounded. At zero use Poincaré's inequality.

Let $y_0$ be the unperturbed stationary function. For $k\ge48$,
$$
 |\nabla y_0|+k|y_0|\le C k e^{-k(1-r)/\sqrt2}\qquad(1/2\le r\le1).
$$
Indeed $y_0=I_0(zr)/I_0(z)$. The integrals
$I_j(z)=\pi^{-1}\int_0^\pi e^{z\cos x}\cos(jx)\,dx$ for $j=0,1$ follow from the series. They give $|I_j(zr)|\le C e^{r\operatorname{Re}z}/\sqrt k$ on the annulus. For the denominator, changing variables to $\sqrt k\,x$ in the integral for $\sqrt k e^{-z}I_0(z)$ gives a nonzero Gaussian limit by dominated convergence, using $1-\cos x\ge 2x^2/\pi^2$. Nonvanishing covers the remaining compact range. For $k\le48$ the unperturbed solution and gradient are bounded by (3) and continuity at zero.

Put $L=1$ for the low-frequency argument and $L=k$ for the high-frequency argument. Write $a_f=a_0+a_1+a_2+\cdots$ and similarly for $\mathcal L_f$, by degree in $M$ (indices here are degrees). At every point the coefficient of order $j=1,2$ is bounded by $C|M|^j$ and the remainder after degree two by $C\delta_f |M|^2$, by the inverse matrix expansion. Let $l_f(v)=\int_B Jv$ at low frequency and zero at high frequency, and expand it likewise. Define the linearized response $y_1$ of zero trace by
$$
 a_0(y_1,v)=l_1(v)-a_1(y_0,v).
$$
Using (13) and the bounds on $y_0$, we have
$$
 \begin{aligned}
 \|y_1\|_k+\|y_f-y_0\|_k &\le C L N_k(f)^{1/2},\\
 \|y_f-y_0-y_1\|_k &\le C\delta_f L N_k(f)^{1/2}.
 \end{aligned} \tag{14}
$$
In detail, the difference equation with form $a_f$ has right side
$(l_f-l_0)(v)-(a_f-a_0)(y_0,v)$. Cauchy–Schwarz bounds its norm by $C L N_k(f)^{1/2}$, using Poincaré for the low-frequency forcing. Subtract the equation for $y_1$. The coefficient remainders beginning at degree two supply an additional $\delta_f$, and the form difference on $y_1$ has the same small factor. Coercivity gives (14).

By stationarity and symmetry, $\mathcal L_f(y_f)=\mathcal L_f(y_0)-a_f(y_f-y_0,y_f-y_0)$. Thus
$$
 \mathcal L_f(y_f)-\mathcal L_0(y_0)
 =\mathcal L_1(y_0)+\mathcal L_2(y_0)-a_0(y_1,y_1)
       +O(\delta_f L^2 N_k(f)).
$$
Here the direct remainder on $y_0$ is bounded using (13) again. Divide by the appropriate factor from the formula for $Q_\Omega/Q_B$. At high frequency $|s^2 Q_B|\asymp k^2$ by (3), (8) and $|D_1-\lambda_1|\le4$. At bounded frequency $|Q_B|$ is bounded below. In the high-frequency expansion we always keep the area term fixed at $\pi/s$, even when evaluating the separate Taylor coefficients on auxiliary directions.

The resulting quadratic form is bounded by $C N_k(f)$ and its polar form by $C\sqrt{N_k(f)N_k(h)}$. The linear form depends only on the mean by rotational symmetry. Indeed for each fixed $k$ it is continuous on $H^1$ by (13) and Cauchy–Schwarz. One may average first on trigonometric polynomials and then pass by density. Its coefficient is $O(1/(1+k))$. For the latter, take $f=1$ in the linear coefficient. At high frequency the integral of the squared boundary layer is $O(1/k)$ after the division just described. At low frequency all terms are bounded.

Since $(1+k)(1+m^2)\ge1+k+|m|$ at integer $m$, we have $\langle g^2\rangle/(1+k)\le N_k(g)$. Now $|b|\le\langle g^2\rangle$, $N_k(b)\le\delta_g^2 N_k(g)$ and $\delta_f\le2\delta_g$. Replacing $f$ by $g$ in the quadratic form therefore incurs an error $O(\delta_g N_k(g))$. In the linear term replace $b$ by $-\langle g^2\rangle/2$ at cost $O(\delta_g^2 N_k(g))$. The combined homogeneous quadratic term is precisely (4) by evaluation on trigonometric polynomials. The form bounds and density in $H^1$ extend this identification to every Lipschitz $g$. This proves (12). Importantly, approximation is only used to identify the quadratic coefficient. The remainder estimate itself already holds for Lipschitz graphs.

## 6. Centering and the sharp perimeter scale

For convex domains of area $\pi$, $d\to0$ implies convergence to $B$ in Hausdorff distance after centering at the centroid. Indeed the diameters are at most half the perimeters, so every sequence has a Hausdorff convergent subsequence of closures by convex compactness. A lower-dimensional limit is impossible since its shrinking neighborhoods have vanishing area. Area, perimeter and the centroid are continuous at the full-dimensional limit, by convergence of indicators almost everywhere and the width formula for perimeter. Equality in planar isoperimetry identifies the limit. These facts also follow by taking uniformly convergent subsequences of the support functions, which are equibounded and equi-Lipschitz.

If $(1-\epsilon)B\subset\Omega\subset(1+\epsilon)B$, the radial function $R=1+f$ is Lipschitz since $1/R$ is the support function of the polar body. At differentiability points the distance from the origin to the supporting line is $R^2/\sqrt{R^2+(R')^2}\ge1-\epsilon$. Thus $\delta_f\to0$ with $\epsilon$. The centroid condition reads $\langle R^3 e^{i\theta}\rangle=0$, so $|g_1|=O(\langle g^2\rangle)$ by expanding about $1+b$. Hence for small $\delta_g$ the two first harmonics contribute at most $C\delta_g^2 N_k(g)$ to $N_k(g)$. The remaining sum in (1) is comparable to $N_k(g)$.

Finally $N_k(g)\le C\delta_g^2/(1+k)$ by Parseval. Taking the squared modulus in (12), we obtain
$$
 G_\Omega(k)=4\sum_{|m|\ge2}\operatorname{Re}\{A(D_{|m|}-D_1)\}|g_m|^2
             +O(\delta_g N_k(g)).
$$
Equations (5) and (12) prove Theorem 1 by taking the perimeter excess sufficiently small. The same argument restricted to $k\ge48$ uses §3 alone for the sign, without §4.

**A tail estimate for convex radial graphs.** Let $E=\langle (g')^2\rangle$. Expanding the perimeter integrand $\sqrt{R^2+(R')^2}$ and using area gives
$$
 d=\tfrac12(E-\langle g^2\rangle)+O(\delta_g E)\asymp E .
$$
For the comparison use the first harmonic estimate and the spectral gap for $|m|\ge2$. We claim that a fixed fraction of $E$ is carried by $|m|\le C E^{-1/2}$ when $E>0$ is small. Convexity is important here.

Specifically, $g''\le C$ in distributions with an absolute constant for these near-disks. To see this put $u=1/R$, a support function. The inequality $u''+u\ge0$ follows from $u(\theta+h)+u(\theta-h)\ge2\cos(h)\,u(\theta)$ by testing against nonnegative functions. Smooth $u$ by a positive periodic mollifier. The smooth reciprocals satisfy $(1/u)''\le 1/u+2(u')^2/u^3$, uniformly bounded by the Lipschitz and lower bounds. Pass to distributions. Thus $\sigma=C-g''$ is a positive measure with normalized Fourier coefficients $\sigma_0=C$, $\sigma_m=m^2g_m$ for $m\ne0$.

For each integer center $j$ and integer $N\ge1$ the Fejér kernel gives
$$
 \sum_{|m-j|\le N}|\sigma_m|^2
 \le 2\sum_{|m|<2N}\left(1-\frac{|m|}{2N}\right)|\sigma_m|^2
 \le 2(C^2+4N^2 E). \tag{15}
$$
Indeed use triangular weights centered at $j$, which are at least $1/2$ on this block. Their weighted sum is the double integral against the positive measure of the Fejér kernel at the angular difference times a unit phase. Removing the phase bounds it by the unshifted sum.

Take $N=\lceil E^{-1/2}\rceil$ and cover each tail $|m|\ge JN$ by consecutive blocks of length $N$. Equation (15) yields
$$
 \sum_{|m|\ge JN}m^2|g_m|^2
 \le \frac{C'}{N^2}\sum_{l\ge J}l^{-2}\le C'' E/J,\qquad J\ge2.
$$
Choose $J$ large and fixed. The first harmonics are negligible as above. Inserting the remaining energy in (1) proves (2) for small $d$, at all frequencies.

**Sharpness.** For $n\ge2$ take $g(\theta)=\alpha n^{-2}\cos(n\theta)$ with $\alpha=1/10$ and use the area correction $b$ from §5. The centroid is zero by symmetry and $R^2+2(R')^2-RR''>0$ since $R>\alpha\ge |R''|$. These smooth strictly convex sections satisfy $d\asymp n^{-2}$. Equation (1) gives $G_\Omega(k)\asymp d/(1+k+d^{-1/2})$ uniformly in $k$, proving the two-scale assertion.

## 7. Excluding high-frequency counterexamples globally

We give the estimates also for thin or nonsmooth sections, without any curvature lower bound. Write $r=P/(2\pi)=1+d$, $\rho$ for the inradius, $h(x)$ for distance to the boundary and $P(t)$ for the perimeter of $\{h>t\}$, set to zero at and after extinction. The distance is the infimum of distances to supporting lines, hence concave. By convex inclusion, the width formula and dilating about an incenter,
$$
 P(1-t/\rho)\le P(t)\le P \quad(0<t<\rho),\qquad
 \pi=\int_0^\rho P(t)\,dt,\qquad (2r)^{-1}\le\rho\le1/r . \tag{16}
$$
The equality is coarea and $|\nabla h|=1$ almost everywhere. Let $F_\Omega=s Q_\Omega/\pi$.

**Very large perimeter.** Let $\lambda$ run over the positive Dirichlet eigenvalues, with probability weights equal to the squared projections of the constant function divided by $\pi$. By spectral expansion and the triangle inequality,
$$
 1-|F_\Omega|\ge
 \mathbb E\left[1-\frac{k^2}{\sqrt{\lambda^2+k^4}}\right]
 \ge \tfrac12\mathbb E\left[\left(\frac{\lambda}{\lambda+k^2}\right)^2\right]
 =\frac1{2\pi}\int_\Omega w^2 .
$$
Here $w$ solves $(-\Delta+k^2)w=0$ with trace one. The scalar inequality follows by rationalizing. Comparing to the real exponential of minus $k$ times distance to each supporting line gives $w\ge e^{-kh}$ by the maximum principle. Integrating only to $\min(\rho/2,1/(2k))$ and using (16) yields
$$
 1-|F_\Omega|\ge\frac1{8e}\min\{1,r/k\}. \tag{17}
$$

**Bounded perimeter.** We recall the distance estimate of [1, §7]. For $z=k e^{i\pi/4}$ put $v=1-su$ and $e_z=e^{-zh}$. We have $|v|\le1$ by subharmonicity, equivalently by testing the bilinear weak equation with $\bar v(1-1/|v|)_+$ on $|v|>1$, extended by zero elsewhere, and taking the real part. The positive measure $\mu=-\Delta h$ projects under $h$ to $-dP(t)$, including any jump at $\rho$. Indeed for a smooth test $\psi$ supported in $(0,\infty)$,
$$
 \int_\Omega\psi(h)\,d\mu
 =\int_\Omega\psi'(h)|\nabla h|^2\,dx
 =\int_0^\infty\psi'(t)P(t)\,dt .
$$
One can smooth the compactly supported Lipschitz test in the first equality. The total mass is $P$ by (16), and the mass up to distance $t$ is at most $Pt/\rho$.

The distributional chain rule gives $(-\Delta+s)e_z=-z e_z\mu$, obtained by testing the equation for $h$ against the product of $e_z$ and a smooth compactly supported test. Pairing $v-e_z$ with the solution $u$ by bilinear symmetry and integrating $e_z$ by coarea then gives
$$
 \int_\Omega(v-e_z)=z\int_\Omega u e_z\,d\mu,\qquad
 \int_\Omega v=P/z-z^{-1}\int_\Omega v e_z\,d\mu .
$$
For the measure pairing, $u$ is continuous up to the boundary with zero boundary values. Indeed the forcing $-\Delta u=v$ is bounded, and comparison of the real and imaginary parts with the quadratic barrier $t(D-t)/2$ between a supporting line and a parallel line at distance $D$ greater than the diameter gives boundary continuity. Uniform and $H^1_0$ approximation by smooth interior tests follows by zero extension, shrinking the support toward an interior point and mollification. This justifies the identity also at corners.

With $\operatorname{Re}z=k/\sqrt2$, integrating the cumulative mass bound against the exponential now yields
$$
 \left|F_\Omega-(1-2r/z)\right|\le\frac{2\sqrt2\,r}{\rho k^2}
 \le\frac{4\sqrt2\,r^2}{k^2}.
$$
In particular $|F_B|\ge 1-2/k$ for sufficiently large $k$. Uniformly for $1\le r\le100$,
$$
                  |F_\Omega|=1-\sqrt2\,r/k+O(k^{-2}).
$$

For $1+d_0\le r\le100$, subtract the last estimate from the disk estimate. Once $k$ is sufficiently large depending only on $d_0$, $|F_B|-|F_\Omega|\ge d/(\sqrt2 k)$. For $r\ge100$ and $k\ge100$, (17) and the disk lower bound give a positive absolute multiple of $\min(1,r/k)$, since $1/(8e)>2/100$. As $|F_B|\le1$, a positive modulus difference is a lower bound for $G_\Omega$. Combine these bounds with §6 for $d\le d_0$ to conclude Theorem 2. In this last region at high frequency only the analytic part of (5) is needed.

## 8. Scope, checks and source

The results reduce any unresolved comparison to bounded frequencies and sections separated from the disk. Combining with the explicit exclusions of [1], a counterexample would have to satisfy $d_0<d<0.7$ and $11/4<\omega<\min(K^2,324/d^2)$ up to choices of the constants. The thresholds in the reduction are existential. In particular the estimates do not by themselves give a practical mesh size or a numerical upper frequency for an exhaustive search.

**Compactness of the residual problem.** If some section beats the disk, a largest squared response ratio is attained by a convex nondisk at finite positive frequency. Indeed take a maximizing sequence with ratio greater than one. By the exclusions just given, translate to the centroid and take subsequences converging in Hausdorff distance and in frequency. The fixed area and bounded perimeter ensure a full-dimensional limit of area $\pi$. The response is continuous under this convergence. To see this, enclose the varying domains in a fixed box, extend the solutions by zero and use the real part of the energy estimate to bound them in $H^1_0$ of the box. A weak limit vanishes outside the limiting closure. It restricts to $H^1_0$ of the limiting domain by convexity, as is seen by shrinking and mollifying. Every smooth compactly supported test in that domain belongs to all the varying test spaces eventually, by convergence of the support functions and positive clearance. Hence the limit solves the correct equation and the integrals converge. This proves the assertion. We have not determined the maximum in this remaining region.

The [integer certificate](verify_hessian.py) and [recorded output](verify_hessian-output.txt) cover the bounded part of (5). Run the script using Python 3.10 or later with assertions enabled. It tests full intervals using rational enclosures. A separate numerical check (ancillary file `check_shapes.py` omitted) uses the conformal maps
$$
 \zeta\mapsto\frac{\zeta+\epsilon\zeta^{m+1}}{\sqrt{1+(m+1)\epsilon^2}},
 \qquad |\epsilon|(m+1)^2<1 .
$$
These preserve area and give strictly convex images since the real part of $1+\zeta F''/F'$ is positive for these maps $F$. The first normal variation is $\cos(m\theta)$. Pullback preserves Dirichlet energy and weights the mass and right-hand side by $|F'|^2$. A Fourier and Jacobi polynomial discretization compares the normalized squared deficit divided by $\epsilon^2$ after two-amplitude extrapolation to $2\operatorname{Re}(A(D_m-D_1))$. This is a consistency test only. The large-frequency estimates and all perturbation arguments are analytic. This is an AI-assisted partial solution for review.

1. Xinglang Zhang and Zhiqing Cui, [Does a circular pipe maximize flow amplitude under harmonic pressure forcing among convex sections?](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605), Physics Commons PC-90962, [fixed manuscript](https://github.com/DelicateNorman/oscillatory-pipe-flow/blob/27eb01a073e0cf630e768f8ab5d37ce10a250b32/proof.tex). The formulation, earlier exclusion regions and distance identity used in §7 are theirs.
