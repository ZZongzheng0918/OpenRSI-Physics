# A strict interval for the multiplier by radial variation

Assume the common minimizer in [PC-91296](https://github.com/OpenRSI-Foundation/physics-commons/issues/11659) exists and write its multiplier with the convention $DJ+\lambda Dx(T)=0$. Then
$$
                         2.45<\lambda<3 .
$$
This uses [localization](proof.md), the [endpoint formula](endpoint.md), [regularity](phase.md), the [trial upper bound](trial.md), [pure-translation bounds](pure.md), [the tighter residual estimate](trial_energy_rho.md), and only §§1–2 of [the rotating-frame estimates](returns.md). It does not assume a bound from the Euler–Lagrange equation on the multiplier.

Use the half-period and the notation of those proofs. The radial derivatives $\delta J_h,\delta x_h$ at shape $z$ are taken along the direction $z$ itself, with $v=\dot z$. The two half-period costs are equal along this entire variation. For the full displacement, differentiating the composition of two copies at half-pose $((-1/200,0),I)$ gives $\delta x(T)=2\delta x_h$. In particular $\delta J_h+\lambda\delta x_h=0$.

Let $A_s,A_d$ denote the body connection columns in shape coordinates, and let $A_x,A_y,A_\theta$ denote its rows viewed as column vectors. Use the curvature in **these coordinates**
$$
 F=\partial_s A_d-\partial_d A_s+[A_s,A_d],\qquad
 f=\cos\theta F_x-\sin\theta F_y+yF_\theta .
$$
Thus $F$ is $-2$ times the original-angle curvature in the endpoint lemma. That lemma gives
$$
 \delta x_h=\int f(s\dot d-d\dot s).
$$
For the nonvanishing endpoint variation, integration by parts adds the boundary expression $\operatorname{Ad}_{g(\tau)}A(z(\tau))z(\tau)-A(z(0))z(0)$. Its first component vanishes by closure and the pure horizontal half-pose. Right trivialization adds no term to that component since the terminal lateral displacement is zero.

## Two local integral inequalities

For $(\sigma,\ell)=(1,2.45),(-1,3)$ set $\nu=(1-\sigma)2.6935$. We prove
$$
 I=\frac{\sigma}{2}(\delta J_h+\ell\delta x_h)+(1-\sigma)J_h+\nu x_h>0 .
$$
Since $J_h+2.6935x_h<0$ by the trial and $x_h=-0.005$, the function $\delta J_h+\ell\delta x_h$ is strictly positive at the lower test and strictly negative at the upper one. Its only zero is the asserted multiplier.

Write $B=\partial_\rho D(\rho z)|_1$, $D_0=\operatorname{diag}(1/3,5/81)$ and $J_0(s,d)^T=(-d,s)^T$. For $p=\tan((s+d)/2),q=\tan((s-d)/2)$ use $U=p+q,V=p-q$ and define
$$
 c_1=(-4/9+(10/81)(27/32))\nu,\quad
 c_2=(10/81)(27/32-1/2)\sigma\ell ,
$$
$$
 \psi=P_4+c_2 UV+\cos\theta\,c_1UV
           +\sin\theta(P_3+\nu U/3)+2(1-\cos\theta)P_2 .
$$
The coefficient lists for $P_n$ multiply $U^iV^{n-i}/1000$, starting with $i=0$.

| $\sigma$ | $P_4$ | $P_3$ | $P_2$ |
|---|---|---|---|
| $1$ | 42,174,120,1151,17 | 20,0,80,−203 | −19,−75,−75 |
| $-1$ | 1,833,1,793,0 | −3,−1169,−8,−298 | 3,39,8 |

Subtract the time derivative of $z^TD_0z/\kappa+\psi$, whose integral vanishes. Since $\delta u_z=u_z+L^TBv/\kappa$, the remaining integrand is
$$
 |z|^2+2v^T(Cz+h)+v^T Q_0 v,
$$
$$
 \begin{aligned}
 Q_0&=[D^2+\sigma(DB+BD)/2]/\kappa,\\
 C&=[(D+\sigma B/2)L-D_0]/\kappa+\sigma\ell fJ_0/4,\\
 h&=\tfrac12[\nu(\cos\theta A_x-\sin\theta A_y)
                 -\nabla_z\psi-A_\theta\partial_\theta\psi].
 \end{aligned}
$$
The coefficient of the undifferentiated cost is exactly one since $\sigma+(1-\sigma)=1$.

## Exact matrix certificate

The geometric estimates give $|p|,|q|<.15$, $|s|<.104$, $|d|<.240$, $|y|<.09$, $|\theta|<.26$. Consequently $|U|\le.11$, $|V|\le.25$ by the mean value theorem for arctangent. Test the independent intervals
$$
 |\sin\theta|\le.28,\quad .96\le\cos\theta\le1,\quad |y|\le.11.
$$
Also $B=(h_p p\partial_p+h_q q\partial_q)D$ where $h_p=(1+p^2)\arctan(p)/p$ and similarly for $q$, continuously extended at zero. Both belong to $[1,1.02]$ since
$h_p=\int_0^1(1+p^2)/(1+t^2p^2)\,dt\le1+2p^2/3$.
The integrand is affine separately in these five parameters, so it suffices to check vertices. Simultaneous reflection $(p,q,\sin\theta,y,v)\mapsto(-p,-q,-\sin\theta,-y,-v)$ leaves it invariant by reflection of the body equations and the parity of the potential. This permits fixing $\sin\theta=.28$ while checking both signs of the other variables.

Replace each arctangent in $z$ by $t-t^3/3+t^5/5$, obtaining $\widehat z$. Its relative error obeys $|z-\widehat z|\le\epsilon|\widehat z|$ with $\epsilon=10^{-5}$ since $.15^6/[7(1-.15^2/3)]<\epsilon$. This replacement is used only for explicit factors of $z$, retaining the tested parameters in $B$. Young's inequality gives the lower bound
$$
 (1-3\epsilon)|\widehat z|^2+2v^T(C\widehat z+h)+v^T(Q_0-\epsilon CC^T)v .
$$
Test the symmetric three-by-three matrix of this quadratic form in $(1,v)$ after multiplying by the fourth power of the positive common denominator from [the cost proof](proof.md). The code checks the relation of this denominator to the connection denominator exactly. Its variables C, H and Q store the corresponding cleared numerators.

For each parameter vertex put $(p,q)=\pm.15 r(1,\pm w)$ or interchange the entries, with $r,w\in[0,1]$. Divide the first row and column by $r$, checking the necessary powers term by term. In the resulting matrix polynomial use a common degree in each variable and common positive scaling for **all six entries**. Convert each power $r^i$ in degree $N$ at Bernstein index $j\ge i$ by the factor $\binom ji/\binom Ni$, similarly for $w$. On each box check all coefficient matrices positive definite by the three leading principal minors. Nonnegative Bernstein weights sum to one, giving strict positivity throughout the box. If needed subdivide by midpoint de Casteljau, alternating the coordinates. Discard a box only when $.15r(1+w)>.11$ everywhere for equal signs or $.15r(1+w)>.25$ everywhere for opposite signs. The tests include the limiting divided matrices at $r=0$. Thus the original integrand after subtraction is nonnegative and strictly positive whenever $z\ne0$. The nonzero target guarantees such a set of positive measure.

Run the [exact certificate](ratio96_check.py) in this directory with Python 3.7 or later using only the standard library. It imports the existing polynomial helpers. The optional [numerical calibration](ratio96_search.py) used a sample grid and SciPy to choose rational coefficients. No samples or floating-point tolerances enter verification.

~~~text
python -I -B ratio96_check.py
~~~
