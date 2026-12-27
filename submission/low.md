# A global comparison through angular frequency 11/2

Appendix to [Uniform stability of the circular pipe and a high-frequency inequality](proof.md)  
Zongzheng Zhang, Tsinghua University  
Physics Commons PC-90962

**Theorem.** Let $\Omega$ be any bounded open convex subset of the plane with area $\pi$, and let $B$ be the unit disk. For $0\le\omega\le11/2$ the solution of $(-\Delta+i\omega)u=1$ with zero Dirichlet data satisfies
$$
                 |Q_\Omega|=\left|\int_\Omega u\right|\le |Q_B|,
$$
with strict inequality unless $\Omega$ is a disk. The frequency parameter here is $\omega=k^2$ in the [main text](proof.md).

The starting point is the heat-content comparison of Zhang and Cui [1, p. 2]. They obtained strict comparison through $\omega=11/4$. We strengthen the first-moment estimate, compare a real resolvent using the torsion function as a coordinate, and retain a term quadratic in the torsion deficit to control the phase of the response. The last step uses the finite rational certificate verify_low.py [verify_low.py](verify_low.py). The proof does not use stability near the disk.

## 1. Heat content and torsion

Write $L_\Omega=-\Delta_D$ for the positive Dirichlet Laplacian, and
$$
 R_\Omega(s)=\langle 1,(L_\Omega+s)^{-1}1\rangle,\quad
 H_\Omega(t)=\langle 1,e^{-tL_\Omega}1\rangle,\quad
 v=L_\Omega^{-1}1,\quad T_\Omega=\int_\Omega v .
$$
Thus $Q_\Omega=R_\Omega(i\omega)$. Subscripts on functions of a domain will sometimes be dropped. The heat deficit $h=H_B-H_\Omega$ is nonnegative. For completeness, sample Brownian motion with generator $\Delta$ on a dyadic subdivision of $[0,t]$, requiring every sampled position including the initial point to lie in $\Omega$. Integrating the initial point against Lebesgue measure gives a multiple integral of domain indicators and centered Gaussian densities of successive differences. The Brascamp–Lieb–Luttinger rearrangement inequality bounds this by the corresponding integral for $B$. The decreasing limit is $H_\Omega(t)$ by continuity of the paths and immediate crossing of a supporting line upon first contact with the boundary. Contact precisely at terminal time has probability zero. This is the argument of [1].

We assume henceforth that $\Omega$ is not a disk. Put
$$
 \Delta_0=T_B-T_\Omega>0,\qquad c=\Delta_0/T_B=8\Delta_0/\pi .
$$
Strictness follows from Saint-Venant or the level-set argument below. The probability law $d\mu(t)=h(t)\,dt/\Delta_0$ satisfies
$$
 Q_B-Q_\Omega=\Delta_0\,\mathbb E_\mu e^{-i\omega t},
 \qquad \mathbb E_\mu t=
 \frac{\int_B v_B^2-\int_\Omega v^2}{\Delta_0}.
 \tag{L1}
$$
These follow by spectral expansion. In particular all moments used below are finite.

### Convexity and level sets

Write $M=\max v$. The sets $\Omega_a=\{v>a\}$ are convex. Here is a short proof to record the boundary assumptions. In a smooth convex domain let $w=-\sqrt v$, so that
$\Delta w=-(1+2|\nabla w|^2)/(2w)$. A positive maximum of
$w((x+y)/2)-(w(x)+w(y))/2$ on the product of the closures requires an interior midpoint. Both endpoints are interior too. Indeed, moving a boundary endpoint toward the interior midpoint lowers its value of $w$ by at least a positive multiple of the square root of the displacement by the boundary point lemma, whereas the midpoint value changes only linearly. At an interior maximum the three gradients coincide. Taking the second variation of $x,y$ in directions $A e_j,B e_j$ and summing over the two coordinate directions gives
$$
 \frac{(A+B)^2}{4}\Delta w((x+y)/2)
 \le \frac{A^2\Delta w(x)+B^2\Delta w(y)}2 .
$$
With $A=-w(x)$ and $B=-w(y)$ the equation contradicts a positive maximum. Thus $w$ is convex. For general convex domains use smooth convex approximations squeezed between the dilations of factors $1\pm\epsilon$ around an interior point. Such approximations follow by smoothing the support function on the circle and adding a small positive constant. Domain monotonicity and scaling of torsion then give pointwise convergence in the interior.

The torsion function is continuous with zero boundary values by the barrier between two parallel supporting lines. For $m(a)=|\Omega_a|$ and $P(a)=P(\Omega_a)$, the coarea formula, divergence theorem and Cauchy–Schwarz give, almost everywhere on $(0,M)$,
$$
 -m'(a)=\int_{\partial\Omega_a}\frac{dS}{|\nabla v|},
 \qquad m(a)=\int_{\partial\Omega_a}|\nabla v|\,dS,
 \qquad -m'(a)\ge P(a)^2/m(a)\ge4\pi .
 \tag{L2}
$$
Positive regular levels are compact inside $\Omega$. Interior analyticity makes the critical set null, so coarea gives absolute continuity up to the endpoints. In particular $M\le1/4$ and $m(a)\le m_B(a)=\pi(1-4a)_+$. Equality of torsional rigidities would force equality in isoperimetry for almost every level. The nested exhaustion by these disks has a disk as its union.

## 2. A differential estimate on the torsion deficit

For a convex set of area $b$ and perimeter $P$, write $D=P^2/(4\pi)-b$. Its torsion deficit $\Delta=b^2/(8\pi)-T$ satisfies
$$
                     \Delta\le\frac{b^2D}{4\pi(b+2D)} .
 \tag{L3}
$$
To prove this, let $A(l)$ and $p(l)$ be the area and perimeter of the inner parallel set at distance $l$ before extinction at the inradius. Coarea gives $A'=-p$. Convex inclusion and addition of a disk of radius $s$ give $p(l+s)+2\pi s\le p(l)$ while both sets are nonempty. Consequently $p(l)^2-4\pi A(l)$ is nonincreasing, by differentiation as measures on any compact subinterval before extinction (the perimeter is continuous there). Its initial value is $4\pi D$.

In the variational characterization $T=\sup\int(2f-|\nabla f|^2)$ on $H^1_0$, use a function of distance to the boundary, initially zero with derivative $A(l)/p(l)$. This is Lipschitz by isoperimetry. Coarea and integration by parts give
$$
 T\ge\int\frac{A(l)^2}{p(l)}\,dl
 \ge\frac1{4\pi}\int_0^b\frac{x^2}{x+D}\,dx .
$$
Subtracting from disk torsion yields the bound $(bD-D^2\log(1+b/D))/(4\pi)$ for $D>0$. Inequality (L3) now follows from $\log(1+x)\ge2x/(2+x)$ for $x\ge0$, and $D=0$ is immediate.

Set $y=1-4a$ on $0\le a\le1/4$. Define
$$
 b(y)=m(a),\qquad
 F(y)=\frac{b(y)^2/(8\pi)-T(\Omega_a)}{\Delta_0},
 \qquad T(\Omega_a)=\int_\Omega(v-a)_+ .
$$
All quantities are zero on empty levels. The last equality follows by restricting $v-a$ to the superlevel. In particular $0\le F$, $F(0)=0$, $F(1)=1$. At nonempty levels (L2) gives
$$
 \Delta_0 F'=\frac{b b'}{4\pi}-\frac b4\ge\frac D4 .
$$
Here $D$ is evaluated on $\Omega_a$. Rearranging (L3) and using $b\le\pi y$ gives
$$
 F'\ge\frac{\pi b F}{b^2-8\pi\Delta_0 F}
       \ge\frac{F}{y-cF/y} .
$$
The first denominator is $8\pi T(\Omega_a)>0$. On any interval where $F>0$, $X=F/y$ therefore satisfies $X'\ge cX^2/y^2$. Integrate from $y$ to 1, using monotonicity of $F$ to stay on a positive interval. This proves
$$
                 0\le F(y)\le\frac{y^2}{y+c(1-y)} .
 \tag{L4}
$$

The level deficit gives another probability density
$$
 g(y)=\frac{\pi y-b(y)}{4\Delta_0},\qquad
 G(y)=\int_0^y g(v)\,dv,\qquad
 \sigma(y)=y-G(y)+y g(y),\qquad S=\int_0^1\sigma .
$$
Indeed $\int_0^1(\pi y-b(y))\,dy=4\Delta_0$. Expanding $b^2$ gives the exact identity
$F=G-yg+c g^2/4$. Thus by (L4)
$$
 \sigma(y)\ge c\,y(1-y)+\tfrac c4 g(y)^2 .
 \tag{L5}
$$
Integrating $y^{n-1}\sigma(y)$ by parts for integer $n\ge1$ gives
$$
 \int_0^1 y^n g(y)\,dy
 =\frac1{(n+1)^2}+\frac n{n+1}\int_0^1 y^{n-1}\sigma(y)\,dy .
 \tag{L6}
$$
By (L1) and the layer formula for $v^2$, $\mathbb E_\mu t=\int_0^1(1-y)g(y)\,dy/2$. Consequently
$$
                     \mathbb E_\mu t=\tfrac38-S/4<\tfrac38 .
 \tag{L7}
$$

## 3. A second constraint on the heat deficit

We use a real resolvent at shift 12. Define
$$
 f(a)=\frac1{12}\left(1-\frac{I_0(\sqrt{12(1-4a)})}{I_0(\sqrt{12})}\right),
 \qquad
 H(y)=\frac{I_0(\sqrt{12y})^2-I_2(\sqrt{12y})^2}{I_0(\sqrt{12})^2}.
$$
The first function is smooth up to both endpoints by its series and $f(0)=0$. Use $f(v)$ as a trial for
$R_\Omega(12)=\sup_{w\in H^1_0}\int(2w-12w^2-|\nabla w|^2)$ over real functions. It is exact on the disk by $v_B=(1-|x|^2)/4$ and (3) of the main text continued to a positive real shift. The gradient term is $\int_\Omega\int_0^{v(x)} f'(a)^2\,da\,dx$, by testing the torsion equation against this primitive of $f'^2$. The integrand of the full functional after the layer decomposition is therefore $m(a)$ times
$$
 2(1-12f(a))f'(a)-f'(a)^2=H(1-4a).
$$
Here $f'(a)=2I_1(\sqrt{12y})/(\sqrt{12y}\,I_0(\sqrt{12}))$, with its limiting value at zero argument. Subtract the trial value from the exact disk value and use (L6) to obtain
$$
 \mathbb E_\mu e^{-12t}
 =\frac{R_B(12)-R_\Omega(12)}{\Delta_0}
 \le\int_0^1 H(y)g(y)\,dy
 =K+\int_0^1 U(y)\sigma(y)\,dy ,
 \tag{L8}
$$
where $H(y)=\sum_{n\ge0}h_n y^n$ and
$$
 K=\sum_{n\ge0}\frac{h_n}{(n+1)^2},\qquad
 U(y)=\sum_{n\ge1}\frac{n h_n}{n+1}y^{n-1},\qquad
 h_n=\frac{3^n\left[\binom{2n}{n}-\binom{2n}{n-2}\right]}
              {(n!)^2 I_0(\sqrt{12})^2}.
$$
Use zero for a binomial coefficient with negative lower index. The formula follows by multiplying the series and applying Vandermonde's identity. All coefficients are positive. By the endpoint estimates and convexity of $U$,
$$
           K<K_*=\frac{921}{10000},\qquad U(y)\le0.06+0.44y.
 \tag{L9}
$$
The certificate uses terms through degree 20, with the numerator tail dominated by $\sum_{n\ge21}12^n/(n!)^2$, below twice its first term. It uses a lower partial sum for the denominator and checks $U(0)<0.06$ and $U(1)<0.5$.

## 4. Phase control

For a domain write $\theta_\Omega=-\arg Q_\Omega$ and $p=\tan\theta_\Omega$, with $p_B$ defined the same way. Use the spectral probability weights given by the squared projections of 1 divided by $\pi$. For $\ell=1/\lambda$ with $\lambda$ a Dirichlet eigenvalue, these give
$$
 Q_\Omega/\pi=\mathbb E\frac{\ell}{1+i\omega\ell},\qquad
 T_\Omega/\pi=\mathbb E\ell,\qquad 0<\ell\le L=0.173 .
$$
Indeed heat comparison at large time implies $\lambda_1(\Omega)\ge\lambda_1(B)$ since the first eigenfunction is positive. For the disk the first eigenfunction is radial by simplicity and its regular solution is $J_0(\sqrt{\lambda}r)$. Up to $x=1/(4L)$ the alternating series $\sum (-x)^n/(n!)^2$ is decreasing as a function of $x$, since its derivative is at most $-1+x/2<0$. The sum through index 9 at that endpoint is positive, as checked by the script, and is a lower bound.

Suppose now that $|Q_\Omega|\ge|Q_B|$ for $0<\omega\le11/2$. We have $0\le p,p_B\le\omega L<1$. The vectors $1/(1+i\omega\ell)$ have projection at least $1/\sqrt{1+\omega^2L^2}$ in direction $-\arctan(\omega L)$, by $0\le\ell\le L$. Thus $|Q_B|\ge T_B/\sqrt{1+\omega^2L^2}$. Also
$$
 \sin\theta_\Omega=\omega\|u\|_2^2/|Q_\Omega|\ge\omega|Q_\Omega|/\pi,
 \qquad
 |Q_\Omega|/\pi\le\frac{T_\Omega/\pi}{\sqrt{1+\omega^2(T_\Omega/\pi)^2}},
$$
by Cauchy–Schwarz and concavity of $x/\sqrt{1+\omega^2x^2}$ on $x\ge0$. These estimates imply
$$
 p\ge\frac{\omega}{\sqrt{64+(64L^2-1)\omega^2}},\qquad
 1-c\ge\frac{8}{\sqrt{64+(64L^2-1)\omega^2}}>\frac45 .
 \tag{L10}
$$
On the disk, under spectral weights tilted proportionally to $\ell$, the mean of $\ell$ is $(\int_B v_B^2)/T_B=1/6$. A further tilt by $(1+\omega^2\ell^2)^{-1}$ gives the mean $p_B/\omega$. This second tilt increases the expectation of $L-\ell$ by at most a factor $1+\omega^2L^2$. In particular on $w\le\omega\le W$,
$$
 p_B\ge p_*:=w\left[\frac16-(L-1/6)W^2L^2\right].
 \tag{L11}
$$

Let $J(p)=\mathbb E_\mu[\cos(\omega t)+p\sin(\omega t)]$. Projecting (L1) in the direction $-\theta_\Omega$ gives
$$
 \frac{|Q_B|-|Q_\Omega|}{\Delta_0\cos\theta_\Omega}
 = J(p)+\frac{\operatorname{Re} Q_B}{\Delta_0}
 \left(\sqrt{(1+p_B^2)(1+p^2)}-(1+p_Bp)\right)
 \ge J(p)+\frac{(p_B-p)^2}{8c}.
 \tag{L12}
$$
Indeed the parenthesis rationalizes with denominator at most 4 and $\operatorname{Re}Q_B/T_B\ge1/(1+\omega^2L^2)\ge1/2$.

For $0<\omega\le7/2$, the bound
$1-\cos x-p\sin x\le3x/4$ for $x\ge0$ and $0\le p\le1$ gives $J(p)\ge 1-3\omega\,\mathbb E_\mu t/4>0$ by (L7). For $x\le1/2$ use $1-\cos x\le x^2/2$ and $\sin x\ge0$. For $x\ge5$ use $1+\sqrt2$. The intermediate interval is checked at the two endpoint slopes as detailed in §6. Thus (L12) contradicts the assumed comparison in this first frequency range.

## 5. Keeping the quadratic term

Partition $[7/2,11/2]$ into ranges $[w,W]$ as in §6. Take $\rho=0$ up to $4.8$ and $\rho=0.46$ from $4.8$ on, using the applicable choice on each closed interval. For the two bounding slopes $p$ of each range, with constants $\alpha,\beta$ in §6, the certificate checks
$$
 \cos x+p\sin x+\alpha x+\beta e^{-12x/w}
 -\frac{3\alpha W}{8}-\beta K_*+\rho(p_*-p)>\frac1{200}
 \qquad (x\ge0).
 \tag{L13}
$$
Set $x=\omega t$. Since $\omega\ge w$, the exponential is bounded above by $e^{-12t}$. Integrating (L13) and using (L7)–(L9) gives
$$
 J(p)>\frac1{200}-\rho(p_*-p)+
         \int_0^1 [r+v_1(1-y)]\sigma(y)\,dy ,
 \quad r=\frac{\alpha w}{4}-\frac{\beta}2,\quad v_1=0.44\beta .
 \tag{L14}
$$
The constant $r$ is positive throughout. With $\rho=0$ this already gives a positive lower bound at both endpoint slopes.

When $\rho=0.46$, put $r_0=(r-3v_1/40)/(23/20)$. The choices in §6 have $r_0>0$ and
$$
                 \kappa=\frac{29r_0}{48}+\frac{35v_1}{96}\ge\frac9{20}.
$$
We claim that the integral in (L14) is at least $\kappa c$. Indeed $\int y g=1/4+S/2$ by (L6). Projecting $g$ on the two orthogonal functions $1,y-1/2$ in $L^2(0,1)$ and then using weighted Cauchy–Schwarz gives
$$
 \int g^2\ge 1+12(-1/4+S/2)^2\ge 7/4-3S,\qquad
 \int(1-y)g^2\ge2(3/4-S/2)^2\ge 9/8-3S/2.
$$
Keep $(r-r_0)S$ and apply (L5) with weight $r_0+v_1(1-y)$. This gives the lower bound
$$
 \kappa c +\left[r-r_0-c(3r_0/4+3v_1/8)\right]S\ge\kappa c
$$
by $c<1/5$ in (L10). This proves the claim.

Both $J(p)$ and the resulting lower bound are affine in $p$, so the estimate holds throughout the slope interval. In (L12) the extra terms satisfy
$$
 \frac9{20}c+\frac{(p_B-p)^2}{8c}
 \ge \sqrt{\frac9{40}}\,|p_B-p|
 \ge \rho(p_*-p)
$$
by (L11) and $\sqrt{9/40}>0.46$. Thus (L12) is strictly positive at the actual slope, again contradicting the assumption. This completes the proof subject to the finite checks below.

## 6. Finite certificate

All decimals in the proof and tables stand for exact rationals. The frequency endpoints, in increasing order, are
$$
 3.50,\ 4.20,\ 4.50,\ 4.80,\ 5.00,\ 5.20,\ 5.30,\ 5.40,\ 5.45,\ 5.47,\ 5.49,\ 5.50 .
$$
Each pair of consecutive endpoints gives one closed interval. The two triples in each row below are $(p,\alpha,\beta)$. The row is selected by the left endpoint $w$.

| Left endpoint | Lower triple | Upper triple |
|---|---|---|
| $w=3.50,4.20$ | $(0.39,0.95,1.13)$ | $(0.85,1,1.50)$ |
| $w=4.50$ | $(0.47,0.95,1.13)$ | $(0.85,1,1.50)$ |
| $w\ge4.80$ | $(0.50,1.01,1.22)$ | $(0.96,1.21,2.52)$ |

The certificate [verify_low.py](verify_low.py) checks (L10) for inclusion of all admissible slopes using its increasing lower bound at $w$ and the upper bound $WL$. It also checks the constants in (L11)–(L14). For (L13) at $x\ge5$, replace $\cos x+p\sin x$ by $-1-p$, $\alpha x$ by $5\alpha$ and the exponential by zero. On $[0,5]$ use the grid of step $1/50$. At each grid point the Taylor series through degree 90 of sine, cosine and the exponential on the negative axis have absolute errors at most $18^{91}/91!$ by Taylor's theorem, since every argument has modulus at most $12\cdot5/3.5<18$. The second derivative of the left side of (L13) has modulus bounded by $M_2=1+p+\beta(12/w)^2$. On each segment of length $h_0$ the linear interpolation error is at most $M_2 h_0^2/8$. Subtracting this allowance at every grid point proves the strict bound between points as well. The elementary inequality in §4 uses the same procedure on $[1/2,5]$ with $M_2=2$.

Run `python -I -B verify_low.py` with Python 3.10 or later. The script uses only integers and rational arithmetic in the standard library. The recorded output [verify_low-output.txt](verify_low-output.txt) reports 11 closed frequency intervals and 5,522 scalar grid bounds for (L13).

## Source

1. Xinglang Zhang and Zhiqing Cui, [Does a circular pipe maximize flow amplitude under harmonic pressure forcing among convex sections?](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605), PC-90962, [fixed manuscript](https://github.com/DelicateNorman/oscillatory-pipe-flow/blob/27eb01a073e0cf630e768f8ab5d37ce10a250b32/proof.tex), especially p. 2 on the heat comparison and the first time moment.
