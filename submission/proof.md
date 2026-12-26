# Widening a floating elastic strip preserves an odd guided wave

Zongzheng Zhang, Tsinghua University  
Full solution for review at [Physics Commons PC-90963](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90963)

**Abstract.** We prove persistence of the subthreshold odd mode at every positive detuning in the stated deep-water model. The proof evaluates a width variation at the symmetry plane. At a threshold the displacement and its second-order companion have positive central derivatives. To prove the signs we separate a single pole of the interior sine transform and bound the rest on a fixed complex line. The frequency of the unique odd mode decreases strictly. We obtain the quadratic gap at onset, characterize the critical detuning for each material and compute the leading exponential approach to the single-edge limit. For soft plates the critical detuning is asymptotic to $4\nu^4p^{3/2}$ and the onset acquires an explicit detuning factor.

## 1. Statement and reduction to a minimum

We use the weak problem of Xinglang Zhang and Zhiqing Cui [1]. The answer to their question about loss is **no**. Theorem 1 gives an independent proof of persistence, also claimed in [4]. Theorems 2–6 quantify the mode and its dependence on width and detuning. The half-width is $a>0$, the plate interval is $I=(-a,a)$, and
$$
p>0,\qquad \gamma=1/p,\qquad 0<\nu\le 1/2,\qquad 0<\eta<1.
$$
Write $H$ for the whole-line Fourier multiplier $(1+k^2)^{-1/2}$. The displacement $w$ is real, odd and in $L^2(\mathbb R)$, with restriction in $H^2(I)$. Jumps at the plate edges are allowed. Write
$$
\begin{aligned}
 E&=\|w\|_2^2+p\int_I[(w''-\nu w)^2+2(1-\nu)(w')^2+(1-\nu^2)w^2],\\
 M&=\langle w,Hw\rangle+p(1-\eta)\int_I w^2.
\end{aligned}
$$

**Theorem 1.** For fixed $p,\nu,\eta$ as above the set of half-widths supporting an odd mode of $E=\lambda M$ with $0<\lambda<1$ is either empty or an open ray $(a_*,\infty)$ with $a_*>6$. In particular there is no pair $a_1<a_2$ with a mode at the smaller width and none at the larger one.

We recall the threshold reduction of [1, §§3–5], giving details to specify the functional setting. Put $Q=E-M$. Integration by parts gives
$$
 Q=\langle w,(1-H)w\rangle+
 2p\left(\int_0^a [(w'')^2+2(w')^2+\eta w^2]\,dx-2\nu w'(a)w(a)\right). \tag{1}
$$
The eigenvalue notation means $E(w,v)=\lambda M(w,v)$ for every admissible $v$, using the polarized forms. For odd $w$ it suffices to test odd $v$ by reflection symmetry. A mode exists exactly when some odd trial gives $Q<0$. Indeed in that case $\lambda_*=\inf E/M\in(0,1)$ since $E\ge\|w\|_2^2$ and $M\le(1+p)\|w\|_2^2$. A minimizing sequence with $M=1$ is bounded in the joint $L^2$ and plate $H^2$ norm. Take a weak limit. The trace product converges and the remaining forms in $Q+(1-\lambda_*)M$ are weakly lower semicontinuous. A zero limit is impossible since the trace term would vanish while $(1-\lambda_*)M$ stays positive. The limit attains the infimum and gives a weak eigenvector. Even tests vanish by parity. The converse follows from the eigenvalue identity.

Since $M$ is strictly positive on nonzero displacements, the lower bound $\lambda_*\ge 1/(1+p)$ also applies to the lowest odd mode whenever it exists. A negative direction has $w(a)\ne0$. Hence we may impose $w(a)=1$. We use a local representation of the water energy, with depth $z>0$, and work on $x>0$ by oddness. Write $e(z)=e^{-z}$ and $\|\cdot\|_z$ for the $L^2(0,\infty)$ norm in depth. Define
$$
 \mathcal D(u)=\int_0^\infty
       (\|u_x\|_z^2+\|u_z+u\|_z^2)\,dx,\qquad
 \mathcal R_a(w,u)=\mathcal D(u)+\int_0^a (w(x)-u(x,0))^2\,dx .
$$
Use the completion $\mathcal U$ of quadrant $H^1$ functions with zero trace at $x=0$ in the norm $\mathcal D^{1/2}$. This norm controls $H^1((0,R)\times(0,\infty))$ for every finite $R$ by integrating $u_x$ from zero and using $u_z=(u_z+u)-u$. In particular all bounded-interval traces are well defined.

For $w\in H^2(0,a)$ with $w(0)=0$, $w(a)=1$, and $u\in\mathcal U$, set
$$
 \mathcal F_a=\int_0^a((w'')^2+2(w')^2+\eta w^2)\,dx
             -2\nu w'(a)+\gamma\mathcal R_a(w,u),\qquad
 m(a)=\min_{w,u}\mathcal F_a . \tag{2}
$$
This is the infimum of $Q/(2p)$ under the normalization. In fact, before eliminating the exterior displacement, extend the mismatch integral in $\mathcal R_a$ to all $x>0$ and use ordinary $H^1$ fields. Its sum with $\mathcal D$ expands to the integral of $w^2-2wu(x,0)$ plus the bulk integral of $|\nabla u|^2+u^2$. Reflect oddly. For fixed full displacement the minimizing Fourier component in depth is
$\widehat w(k)\exp(-z\sqrt{1+k^2})/\sqrt{1+k^2}$, by completing the square in the half-line energy. This field lies in $H^1$, and the minimum on the quadrant is $\langle w,(1-H)w\rangle/2$. Eliminating the exterior displacement first instead sets it equal to $u(x,0)$ there. Taking the completion leaves the infimum unchanged by local trace continuity. The odd plate extension is in $H^2(I)$ because $w(0)=0$. A strict negative value in the completion persists for approximating ordinary fields, giving an admissible negative trial in (1).

The positive quadratic part in (2) is continuous and coercive on the homogeneous variation space by $\eta,\gamma>0$. Thus the normalized minimum is attained uniquely and is negative exactly for the desired widths. The completed field need not supply a full-line threshold eigenfunction.

## 2. Estimates at a zero of the minimum

Suppose $m(a)=0$ and let $(w,u)$ minimize (2). First, $a>6$. To see this put $g=w'$, $Jg=\int_0^a g$ and $Lg=g(a)$. In the space with squared norm $\int_0^a((g')^2+2g^2)$ the representatives of $J,L$ are $1/2$ and $\cosh(\sqrt 2 x)/(\sqrt2\sinh(\sqrt2 a))$. The largest ratio of $2\nu(Lg)(Jg)$ to the squared norm is
$$
 \nu\left(\frac12+\sqrt{\frac a{2\sqrt2}\coth(\sqrt2 a)}\right).
$$
This follows by diagonalizing the symmetrized outer product of the two representatives. It increases with $a$ since $x\coth x$ does, and is less than one at $a=6$, even for $\nu=1/2$. This proves the assertion and also $m(a)>0$ for $a\le6$.

Writing $G=g(a)$, we have $\int_0^a((g')^2+g^2)\ge \tanh(a)G^2$ by comparison with $G\cosh x/\cosh a$. Consequently
$$
 \int_0^a(g^2+\eta w^2)+\gamma\mathcal R_a
 \le 2\nu G-\tanh(a)G^2\le \frac{1}{4\tanh a}<0.251. \tag{3}
$$
Since $\int_0^a 2wg=1$, this gives $\sqrt\eta<0.251$. In particular $\eta<0.064$.

Put $v(x,z)=u(x,z)-w(x)e(z)$ on the plate. Integrating the depth cross term gives
$$
 \mathcal R_a=\int_0^\infty\|u_x\|_z^2\,dx+
 \int_0^a(\|v_z\|_z^2+\|v\|_z^2)\,dx+
 \int_a^\infty\|u_z+u\|_z^2\,dx .
$$
As $v(0,\cdot)=0$ and $\|e\|_z^2=1/2$, Cauchy–Schwarz in the joint plate-depth norm gives
$$
 \gamma\|v(a,\cdot)\|_z^2\le2\gamma\|v\|\|v_x\|
 \le \sqrt{1+\gamma/2}\,(\gamma\|v\|^2+\gamma\|u_x\|^2+\|g\|^2).
$$
Here the last norm is in $x$. Thus, writing $T=\sqrt\gamma(1+\gamma/2)^{1/4}$, we have
$$
 \gamma\|v(a,\cdot)\|_z\le0.51 T . \tag{4}
$$

A second consequence is $\gamma<0.6a$. Take $F=1$ on $[0,a-1]$ and $F=a-x$ on the last unit interval. Use $w=2\langle u-v,e\rangle_z$ and integrate by parts to obtain
$$
 1=\int_0^a g(1-F)+2\int_0^a\langle u_x,e\rangle_z F
                   +2\int_0^a\langle v,e\rangle_z F'.
$$
Cauchy–Schwarz and (3) imply
$$
 1\le0.251\left(\frac13+\frac{2a+2/3}{\gamma}\right).
$$
This proves the bound since $a>6$. In particular $T<0.42a$, by substituting $0.6a$ and noting that the ratio to $a$ decreases.

## 3. The interior transform

Write $h=w-w''$ and $b=1-\nu$. The Euler equations of (2) in $0<x<a$ are
$$
\begin{gathered}
 (1-\partial_x^2)w=h,\qquad
 (1-\partial_x^2)h=(1-\eta-\gamma)w+\gamma u(x,0),\\
 (1-\partial_x^2-\partial_z^2)u=0,\qquad -u_z(x,0)=w(x),\\
 (w(0),h(0))=(0,0),\qquad (w(a),h(a))=(1,b).
\end{gathered} \tag{5}
$$
Indeed the water variation on this interval is the usual Helmholtz energy with Neumann data $w$. The trace $u(x,0)$ is locally square integrable up to both ends, so the plate equation gives $w\in H^4(0,a)$. Varying the two free endpoint slopes gives $w''(0)=0,\ w''(a)=\nu$. We use only $u(a,\cdot)$ at the edge, with no assumption on corner derivatives.

For $k_n=n\pi/a$, $n\ge1$, let $w_n,h_n,u_n$ denote the integrals against $\sin(k_n x)$ from zero to $a$, with no normalization. Put $s=1+k^2$ and take the square root with positive real part for $\operatorname{Re}s>0$. Define
$$
\begin{aligned}
 A(s)&=\frac{1}{\sqrt s(1+\sqrt s)},&
 V(s)&=\int_0^\infty v(a,z)\frac{\exp(-\sqrt s\, z)}{\sqrt s}\,dz,\\
 D(s)&=s^2-1+\eta+\gamma(1-1/\sqrt s),&
 W(s)&=\frac{s+b+\gamma A(s)+\gamma V(s)}{D(s)},\qquad
 K(s)=s W(s)-1 .
\end{aligned}
$$
Then
$$
 (w_n,h_n)=(-1)^{n+1} k_n (W(1+k_n^2),K(1+k_n^2)). \tag{6}
$$
For detail set $c_n=(-1)^{n+1}k_n$ and evaluate $s$ at $k_n$. Integrating the plate equations yields $sw_n-h_n=c_n$ and
$sh_n=(1-\eta-\gamma)w_n+\gamma u_n(0)+c_n b$.
The depth equation is $(s-\partial_z^2)u_n=c_n u(a,\cdot)$ with $-u_n'(0)=w_n$. This follows weakly by using the sine extended by zero in $x$ as a test and integrating once more in $x$. Testing in depth against $\exp(-\sqrt s\,z)/\sqrt s$ gives
$u_n(0)=w_n/\sqrt s+c_n(A(s)+V(s))$. These identities give (6).

Set
$$
 F_w(k)=k^2W(1+k^2)-1,\qquad F_h(k)=k^2K(1+k^2)-b .
$$
Using $F_h=sF_w+\nu$ gives
$$
\begin{aligned}
 D F_w&=-\nu(s-1)-\eta+\gamma(s-1)V,\\
 D F_h&=\nu(s-1)-\eta(s-\nu)+\gamma(s-1)(\nu A+sV).
\end{aligned}\tag{7}
$$
In particular the trace transforms after subtracting their constant parts are integrable. Indeed,
$$
 \gamma|V(s)|\le\frac{0.51 T}{\sqrt{|s|}\sqrt{2\operatorname{Re}\sqrt s}} \tag{8}
$$
by (4). The function $V(s)$ is analytic on $\operatorname{Re}s>0$ by local uniform bounds on its differentiated kernels. The functions $W,K$ are meromorphic there. For $|\operatorname{Im}k|\le0.9$ both functions in (7) are $O(|\operatorname{Re}k|^{-3/2})$ at infinity for fixed parameters.

Subtract the linear functions $x/a,bx/a$ from $w,h$ respectively. The remaining sine series vanish at both endpoints and their differentiated series converge absolutely and uniformly by (6)–(8). Using $F_w(0)=-1,\ F_h(0)=-b$ and evenness yields
$$
 (w'(0),h'(0))=-\frac1a\sum_{n\in\mathbb Z}(-1)^n(F_w(k_n),F_h(k_n)). \tag{9}
$$

## 4. A strictly positive central response

Let $\ell$ be the real zero of $D$ in $(0,1)$. It exists uniquely by strict increase and $D(1)=\eta$. Also
$$
 \ell\ge\sqrt{1-\eta}>1-0.18^2,\qquad
 r=\sqrt\ell>0.98,\qquad \kappa=\sqrt{1-\ell}\in(0,0.18).
$$
Here the strict estimate uses $\sqrt\eta<0.251$ from (3). On the right half-plane the factorization
$$
 D(s)=(s-\ell)\left(s+\ell+\frac{\gamma}{r\sqrt s\,(r+\sqrt s)}\right) \tag{10}
$$
excludes any further zeros. The last denominator has positive real part, since $\sqrt s(r+\sqrt s)=s+r\sqrt s$. The only possible poles in $|\operatorname{Im}k|\le0.9$ are therefore $\pm i\kappa$.

The coefficient of $(s-\ell)^{-1}$ in $W$ is
$$
 C=\frac{\ell+b+\gamma A(\ell)+\gamma V(\ell)}
          {2\ell+\gamma/(2r^3)}>\frac12 . \tag{11}
$$
To check the sign, $b\ge1/2$, $A(\ell)\ge1/2$, $1/(4r^3)<0.27$ and $\gamma|V(\ell)|<0.38T$. With $t=\gamma/2$, $t/(1+t)^{3/2}\le2/(3\sqrt3)<0.4$. Hence $0.38T<0.46(1+t)\le1/2+0.23\gamma$, proving (11).

For either function $F$ in (9) integrate $F(k)/\sin(ak)$ on a rectangle with horizontal sides at $\pm i\beta$, $\beta=0.9$, and vertical sides at real parts $\pm(N+1/2)\pi/a$. The vertical integrals tend to zero. The real poles have residues $(-1)^n F(k_n)/a$. At the two imaginary poles the sum of the residues for $F_w$ is $C\kappa/\sinh(\kappa a)$, and for $F_h$ it is $\ell$ times this. For example at $i\kappa$ the residue of $F_w$ itself is $i\kappa C/2$. Consequently (9) becomes
$$
 (w'(0),h'(0))=(1,\ell)\frac{C\kappa}{\sinh(\kappa a)}+(\epsilon_w,\epsilon_h),
 \qquad
 |\epsilon_j|\le\frac{\int_{\mathbb R}|F_j(x+i\beta)|\,dx}{\pi\sinh(\beta a)} . \tag{12}
$$
This estimate uses conjugation symmetry and $|\sin(a(x+i\beta))|\ge\sinh(\beta a)$.

We give explicit bounds to keep (12) uniform even at very small detuning. On $k=x+i\beta$,
$$
 \operatorname{Re}s=x^2+0.19,\quad |s|\le x^2+1.81,\quad
 \frac{|k|^2}{|s-\ell|}\le\frac{25}{24},\quad
 |D(s)|\ge |s-\ell|(1+x^2).
$$
The quotient estimate follows from $s-\ell=k^2+\kappa^2$, the last inequality from (10). Furthermore
$$
 |A(s)|\le1.61,\quad \gamma |V(s)|\le1.3T,\quad
 \gamma|sV(s)|\le0.51T(1+x^2)^{1/4}.
$$
For the first two use $\operatorname{Re}\sqrt s\ge\sqrt{\operatorname{Re}s}$ in the definitions and (8). For the third use $\operatorname{Re}\sqrt s\ge\sqrt{|s|/2}$ and $1.81<2$. Since $|s-\nu|/|s-1|\le 1+1/0.81$, (7) gives
$$
\begin{aligned}
 \int |F_w(x+i\beta)|\,dx
 &\le \tfrac{25}{24}\pi(0.60+1.3T)<3.4a,\\
 \int |F_h(x+i\beta)|\,dx
 &\le \tfrac{25}{24}\left[\pi(0.65+0.81\gamma)+6(0.51)T\right]<3.4a .
\end{aligned}
$$
Here $\int_{\mathbb R}(1+x^2)^{-3/4}dx\le6$ by splitting at $|x|=1$. The final bounds use $a>6$, $\gamma<0.6a$, $T<0.42a$ and $\pi<22/7$.

In units of $\kappa/\sinh(\kappa a)$ the error is less than
$$
 \frac{3.4a}{\pi}\frac{\sinh(0.18a)}{0.18\sinh(0.9a)} <0.45 . \tag{13}
$$
Indeed $\sinh(\kappa a)/\kappa$ increases with $\kappa$. The displayed expression decreases for $a\ge6$ since its logarithmic derivative is at most $2/a+0.18-0.9<0$ by $\coth t\le1+1/t$. At six it suffices to use $\sinh(1.08)<1.31,\ \sinh(5.4)>110,\ \pi>3$. Both leading coefficients in (12) exceed $0.48$. We conclude
$$
                      w'(0)>0,\qquad h'(0)>0 . \tag{14}
$$

## 5. The crossing direction

Choose a smooth nondecreasing $\chi$ on the positive half-line with $\chi(0)=0$ and $\chi(x)=1$ for $x\ge\delta$, where $0<\delta<a$. Change variable to $X=x+\tau\chi(x)$ and transport $w,u$ without changing their values. For small signed $\tau$ this is an isomorphism between the admissible spaces at $a$ and $a+\tau$, since it is a translation near the plate edge and in the entire exterior. The norm of $\mathcal U$ is equivalent under the transformation by the bounds on the Jacobian. Pulled back to the fixed spaces the quadratic coefficients, linear terms and constants of (2) are continuously differentiable in operator norm, and coercivity persists locally. In fact the changed coefficients involve only bounded derivatives of $\chi$ and powers of $1+\tau\chi'$ and its inverse. Solving for the minimum on the homogeneous variation space by the bounded inverse gives differentiable dependence. Thus $m'(a)$ is the first variation on the transported minimizer, with no contribution from the derivative of the minimizing pair.

The edge term is unchanged. For the second-derivative cost the derivative of the integrand including the Jacobian is $-3(w'')^2\chi'-2w''w'\chi''$. Integrating the second term by parts uses $w''(0)=0$. Together with the remaining costs this gives
$$
 m'(a)=\int_0^\delta\chi'(x)\left[
 -(w'')^2-2w'h'+\eta w^2
 +\gamma\{\|v_z\|_z^2+\|v\|_z^2-\|u_x\|_z^2\}\right]dx . \tag{15}
$$

For clarity, the needed central regularity follows locally from (5). Oddly extend in $x$ across zero. This preserves the weak water equation since a general test reduces to its odd part. The odd extension of the plate function is $H^2$ near zero. Multiplying the water field by a smooth cutoff in $x$ equal to one near zero gives a whole half-plane problem with square-integrable bulk forcing from the cutoff derivatives and $H^2$ Neumann data at $z=0$. Subtract the cutoff boundary data times $e^{-z}$ to make the Neumann condition homogeneous. Even reflection in depth and the Fourier multiplier $(1+|\xi|^2)^{-1}$ now give $H^2$ regularity. Hence $u$ is continuous near zero as an $H^1$-valued function of $x$ in the depth variable, and $u_x$ is continuous into $L^2$ in depth. In particular $v(0,\cdot)=0$ in $H^1$.

Take $\delta\downarrow0$ with nonnegative $\chi'$ of mass one. By (14) and (15),
$$
 m'(a)=-2w'(0)h'(0)-\gamma\|u_x(0,\cdot)\|_z^2<0
                      \qquad\text{whenever }m(a)=0 .
$$
Every zero is a strict downward crossing. If a negative value were followed by a nonnegative one, the first intervening zero would contradict this derivative. Continuity, strict exclusion through width six, and the variational criterion in §1 now prove the theorem.

## 6. The frequency decreases strictly

We now go beyond persistence. Write $t$ for a trial value of the dimensionless squared frequency, $0<t\le1$. Use the same normalization $w(a)=1$ and denote the infimum of $(E-tM)/(2p)$ by $m(a,t,\eta)$. The former $m(a)$ is $m(a,1,\eta)$. Set
$$
 d=1-t(1-\eta)+\gamma(1-t),\qquad c=\gamma t .
$$
Minimizing in the exterior displacement sets it equal to $t u(x,0)$ for $x>a$. Indeed one completes the square in $(1-t)w^2+t(w-u(x,0))^2$ there. The resulting minimum is that of
$$
 \int_0^a [(w'')^2+2(w')^2+d w^2]\,dx-2\nu w'(a)
 +c\left[\mathcal R_a+(1-t)\int_a^\infty u(x,0)^2\,dx\right]. \tag{16}
$$
For $t<1$ use ordinary $H^1$ water fields. The energy controls their full norm. In the exterior use
$$
 \|f'+f\|_z^2+(1-t)|f(0)|^2
 =\|f'\|_z^2+\|f\|_z^2-t|f(0)|^2
 \ge (1-t)(\|f'\|_z^2+\|f\|_z^2),
$$
and in the interior use the identity for $v$ in §2. In particular the minimizer is unique, and dependence on $a,t$ is continuously differentiable locally for $0<t<1$.

At any zero of (16), all estimates of §§2–5 hold with $\eta,\gamma$ replaced by $d,c$. The exterior term is nonnegative, contributes nothing under the central width variation and leaves the interior equations unchanged. No assumption $d<1$ is needed initially since (3) forces $\sqrt d<0.251$. We have proved
$$
 m_a(a,t,\eta)<0\qquad\text{at every zero for }0<t\le1. \tag{17}
$$

**Theorem 2.** On the nonempty existence ray the odd guided eigenvalue $\lambda(a)$ is unique and simple within that subspace. It is continuously differentiable and satisfies $\lambda'(a)<0$. The same strict sign holds for the physical frequency at fixed alongshore wavenumber.

Indeed the form (1) is nonnegative on the codimension-one space $w(a)=0$. Distinct eigenvalues are $M$-orthogonal, so the total dimension of the guided eigenspaces is at most one. At $t=\lambda(a)$ the minimum is zero by the Rayleigh principle. Conversely if the minimum is zero at $t<1$, then $E-tM\ge0$ on the entire odd subspace. For $w(a)\ne0$ divide the displacement by $w(a)$, and for $w(a)=0$ use (1) and $(1-t)M\ge0$. The optimum in (16), with the recovered exterior displacement, attains zero since the auxiliary problem with fixed displacement can only lower its value. Polarizing this nonnegative form gives a weak eigenvector. At that zero
$$
 m_t(a,t,\eta)=-M(w)/(2p)<0 . \tag{18}
$$
This follows by differentiating before minimizing the normalized quadratic form, or by using the minimizing displacement as a fixed trial on both sides of $t$. Here $w$ in (18) includes the odd exterior. Equations (17)–(18) and implicit differentiation prove the claim.

## 7. A quadratic law at the first appearance

We need the exterior energy for fixed edge trace $f=u(a,\cdot)$. Let $B_t$ be the self-adjoint half-line operator $1-\partial_z^2$ with domain consisting of $H^2$ functions $b$ satisfying $b'(0)=-t b(0)$, and form domain $H^1$. No Robin condition is imposed on the edge trace $f\in H^{1/2}(0,\infty)$. Its nonnegative form is the one displayed after (16). The infimum of the exterior bracket with this trace is
$$
 J_t(f)=\|B_t^{1/4}f\|_z^2 .
$$
Indeed for each spectral value $\xi$ minimize the half-line integral of $|y'|^2+\xi |y|^2$ at fixed initial value. The minimum cost is $\sqrt\xi\,|y(0)|^2$, by completing the square, with exponential profile for $\xi>0$. At zero use a cutoff of increasing length. Equivalently use $B_t+\epsilon$ for the upper bound and let $\epsilon$ decrease to zero. These trace forms are continuous on $H^{1/2}$ by the trace extension theorem and testing with an ordinary $H^1$ extension. Indeed the spectral lower bound and any bounded trace lifting give $\|B_t^{1/4}f\|_z^2\le C\|f\|_{H^{1/2}}^2$. For the upper bound the field $\exp(-x(B_t+\epsilon)^{1/2})f$ with distance $x$ from the edge has finite $H^1$ norm. Its regularized energy is $\|(B_t+\epsilon)^{1/4}f\|_z^2$, and its $L^2$ norm is finite since $\epsilon>0$. Control of the depth derivative then follows from $\|u_z\|\le\|u_z+u\|+\|u\|$. Gluing to the interior along the common trace gives the upper bound on passing to the limit. At $t=1$ the lower bound passes to the completion by approximation in $\mathcal U$, which gives strong local $H^1$ convergence and hence convergence of the edge traces in $H^{1/2}$. Thus $J_1$ gives the exterior infimum even if no ordinary $H^1$ field attains it.

Let $e_q(z)=\exp(-qz)$, $e_1=e$, $\psi=\sqrt2 e$. As $\delta=1-t\downarrow0$,
$$
 J_t(f)-J_1(f)=\sqrt{2\delta}\,|\langle f,\psi\rangle_z|^2
                            +O(\delta)\|f\|_z^2 . \tag{19}
$$
Here is a uniform proof of the remainder. Put $q=\sqrt{1+s}$. For $s>0$ the difference $(B_1+s)^{-1}-(B_t+s)^{-1}$ has kernel
$\delta e_q(z)e_q(z')/((q-1)(q-t))$. This follows by adding $e_q(z)e_q(z')/(q-t)$ to the Dirichlet resolvent and checking the boundary condition. Use
$\sqrt x=\pi^{-1}\int_0^\infty s^{-1/2}x/(x+s)\,ds$
and change to $q=1+y$. The difference in (19) equals
$$
 \frac{\delta}{\pi}\int_0^\infty
 \frac{2(1+y)\sqrt{2+y}}{\sqrt y(y+\delta)}
 |\langle f,e_{1+y}\rangle_z|^2\,dy .
$$
For $0\le y\le1$ replace the numerator including the squared pairing by its value at zero. The error before division is bounded by a constant times $y\|f\|_z^2$ by differentiating $e_{1+y}$ in $L^2$. The constant numerator integrated to infinity gives the leading term by $\int_0^\infty dy/(\sqrt y(y+\delta))=\pi/\sqrt\delta$. Its tail costs $O(\delta)\|f\|_z^2$. The true tail obeys the same bound since the scalar weight without $\delta$ is bounded above for $y\ge1$ and
$$
 \int_0^\infty |\langle f,e_q\rangle_z|^2\,dq\le\pi\|f\|_z^2.
$$
For the latter apply the weighted Schur test to $1/(z+z')$ with weight $z^{-1/2}$, using $\int_0^\infty u^{-1/2}/(1+u)\,du=\pi$. This proves (19).

**Theorem 3.** Suppose the existence ray starts at $a_*$. Denote the threshold minimizer there by $(w_*,u_*)$, its edge trace by $f_*$, and put $D_*=-m_a(a_*,1,\eta)>0$. Then
$$
 1-\lambda(a)\ \sim\
 \frac{D_*^2}{2\gamma^2|\langle f_*,\psi\rangle_z|^4}\,(a-a_*)^2
                   \qquad(a\downarrow a_*) . \tag{20}
$$

First the edge pairing cannot vanish. For fixed $w_*$ compare the minimizing field to $w_*e$ on the plate, continued by $e$ in the exterior with arbitrarily slow cutoff. This gives $\mathcal R_{a_*}\le\|g\|^2/2$ for $g=w_*'$. Thus
$$
 \|v(a_*,\cdot)\|_z^2\le2\|v\|^2+\tfrac12\|v_x\|^2
 \le2\mathcal R_{a_*}+\tfrac12\|g\|^2<0.377<\|e\|_z^2 .
$$
Here we used $v_x=u_x-ge$ and (3). Since $f_*=e+v(a_*,\cdot)$, the pairing is positive.

As $a\downarrow a_*$, $\lambda(a)$ tends to one. A smaller limit would give a zero of (16) below one at $a_*$ by continuity, contradicting §5. In coordinates transported as in §5, (19) gives an operator-norm expansion on the fixed interior space by polarization of the uniform quadratic remainder. The change at order $\sqrt\delta$ is just the trace form $\gamma\sqrt{2\delta}|\langle f,\psi\rangle_z|^2$. All other changes at fixed width are $O(\delta)$ in form norm. Local coercivity implies that the minimizer changes in norm by $O(|a-a_*|+\sqrt\delta)$ from the threshold one, by subtracting the two linear Euler equations. Evaluating at the old minimizer therefore changes the new minimum by at most the square of that order times a constant. At $t=\lambda(a)$ we obtain
$$
 0=-D_*(a-a_*)+\gamma\sqrt{2\delta}|\langle f_*,\psi\rangle_z|^2
      +o(|a-a_*|+\sqrt\delta).
$$
Both coefficients are strictly positive in magnitude, proving (20).


## 8. Which materials admit a guided wave?

View the plate from the right edge in the coordinate $y=a-x$. The edge is now at zero, with the plate on the positive side and exterior on the negative side. For $R=a$ or $R=\infty$ define
$$
\begin{aligned}
 \mathcal G_R(w,u)={}&
 \int_0^R ((w'')^2+2(w')^2+d w^2)\,dy+2\nu w'(0)\\
 &+c\left[J_t(f)+\int_0^R
 \left(\|u_y\|_z^2+\|v_z\|_z^2+\|v\|_z^2\right)\,dy\right],
 \qquad f=u(0,\cdot),\quad v=u-we .
\end{aligned}\tag{21}
$$
In this section derivatives of $w$ are in $y$. Take $w\in H^2(0,R)$ with $w(0)=1$ and $u\in H^1((0,R)\times(0,\infty))$. For finite $R$ impose $w(R)=0,\ u(R,\cdot)=0$, recovering exactly (16) after elimination of the exterior. For $R=\infty$ there is no extra condition. Write $m_\infty(t,\eta)$ for the latter minimum, suppressing the dependence on $\nu,\gamma$. This is the problem with one edge. For $t<1$ the full displacement on the open-water side can be recovered as in §6. The same reduction on the whole line, without parity or a factor of two, gives the normalized infimum of $(E-tM)/p$ with plate $(0,\infty)$.

**Convergence of minima and fields.** The homogeneous quadratic part of (21) controls both Sobolev norms, uniformly for $R\ge1$ and parameters in compact subsets of $0<t\le1,\ 0<\eta<1,\ \gamma>0$. Indeed it controls $w$ and $u_y$, and controls $u,u_z$ by adding back $we$. The slope trace is bounded by the norm on the first unit interval. The trace $f$ is bounded in $H^{1/2}$ by the field norm on the first unit strip. Thus the minimum exists uniquely in each case. The trace form is continuous in $t$ at one by (19), and locally below one by uniform exterior coercivity and a bounded trace lifting. In the latter case subtract the lifting, solve on the zero-trace space and use the bounded inverse as in §5.

We have the limit, also along converging parameters in the stated ranges,
$$
                       m(a,t,\eta)\longrightarrow m_\infty(t,\eta)
                    \qquad(a\longrightarrow\infty). \tag{22}
$$
For the upper bound multiply the limiting minimizer by a smooth cutoff equal to one for $y<a/2$ and zero for $y>3a/4$, scaled from a fixed function. This converges in both norms after extension by zero and preserves the traces at zero. For the lower bound use uniform boundedness of the finite minimizers from coercivity and this upper bound. Extract a diagonal weak limit on every fixed strip, with global norms bounded by the same constants. Only the cutoff trial was extended by zero. A finite-width minimizer need not have zero slope at $y=a$, so we compare these functions on $(0,a)$ itself. The constraints pass to the limit. The trace term $J_t$ is weakly lower semicontinuous by positivity, the linear slope term converges, and the integrals are weakly lower semicontinuous on each fixed strip. Let its length increase to infinity. This proves (22). In fact the norm of the difference from the cut off limiting minimizer tends to zero on $(0,a)$, since the energy gap equals the homogeneous quadratic part of this difference. This implies strong convergence of the edge trace. For limiting $t<1$ the optimal exterior fields also converge strongly by the lifting argument above.

**Theorem 4.** For each $p,\nu$ there is exactly one $\eta_c=\eta_c(p,\nu)$ in $(0,1)$ with $m_\infty(1,\eta_c)=0$. A finite width supporting an odd guided wave exists exactly for $0<\eta<\eta_c$. Write
$$
 H_A=\left(\frac{2\nu^2}{\sqrt{(A-2\nu)^2+4\nu^2}+A-2\nu}\right)^2 .
$$
Then
$$
              H_{2+\gamma/2}<\eta_c(p,\nu)<H_2 . \tag{23}
$$
Moreover $\eta_c$ is continuously differentiable and strictly increasing in $p$, with limits $0$ and $H_2$ as $p$ tends to zero and infinity, respectively.

To prove the bounds set $q=\sqrt\eta$, $\alpha=\sqrt{A+2q}$, $G=w'(0)$. Completing squares at $w(0)=1$ gives
$$
\begin{aligned}
 &\int_0^\infty ((w'')^2+A(w')^2+\eta w^2)\,dy+2\nu G\\
 &\quad=\int_0^\infty (w''+\alpha w'+q w)^2\,dy
 +\alpha\left(G+\frac{q+\nu}{\alpha}\right)^2+
 \frac{\eta+(A-2\nu)\sqrt\eta-\nu^2}{\alpha}.
\end{aligned}\tag{24}
$$
The last term is the minimum for $A\ge2$ since the equation killing the square has only decaying solutions for arbitrary initial slope. Its zero occurs at $H_A$. Dropping the water cost at $t=1$ bounds $m_\infty$ below by this minimum for $A=2$, strictly since zero water cost would require $u=we$ and $u_y=0$, impossible in the normalized space. Testing $u=we$ gives an upper bound by the minimum for $A=2+\gamma/2$, as $J_1(e)=0$. It too is strict. A minimizing field of this form would satisfy the interior equation in (5), forcing $w''=0$, again impossible.

The normalized minimum is continuously differentiable in $\eta,\gamma$ by coercivity and the bounded inverse on the fixed half-line. Its two partial derivatives are strictly positive at $t=1$, being the integral of $w^2$ and the water cost in brackets in (21). This proves existence, (23), monotonicity in $p$ and the large-$p$ limit. For fixed $\eta>0$ there cannot be nonpositive minima along $\gamma\to\infty$. Otherwise the plate norms stay bounded by the slope estimate and the water cost tends to zero. Weak compactness gives an admissible pair with zero water cost, a contradiction. This proves the small-$p$ limit.

If $m_\infty(1,\eta)<0$, (22) immediately gives a finite width. Conversely, given a negative finite minimum, raise $\eta$ slightly to $\eta'$ retaining strict negativity. By persistence, $m_\infty(1,\eta')\le0$ by (22), so $m_\infty(1,\eta)<0$. This also excludes every finite width at $\eta=\eta_c$.

When $\eta<\eta_c$, the decreasing eigenvalue tends to some $\lambda_\infty\in(0,1)$ since $\lambda(a)\ge1/(1+p)$. By (22) this is a zero of $m_\infty(t,\eta)$ and gives the single-edge eigenvalue. It is unique by the codimension-one argument of §6 on the half-line. Also, for all sufficiently large $a$ there is a unique $\eta_a\in(0,1)$ with $m(a,1,\eta_a)=0$. Indeed (22) gives opposite signs at two fixed detunings on opposite sides of $\eta_c$, and $m_\eta=t\int_0^a w^2>0$. Then $\eta_a\uparrow\eta_c$ by (17) and (22), and $a_*(\eta_a)=a$.

## 9. Exponential approach to the single edge

**Theorem 5.** Keep $p$ and $\nu$ fixed. Consider either of the following paths of zeros of $m$. Vary $\theta=t=\lambda(a)$ at fixed $0<\eta<\eta_c$, or vary $\theta=\eta=\eta_a$ at fixed $t=1$. Denote the corresponding limit by $\theta_\infty$, respectively $\lambda_\infty$ or $\eta_c$. Use $d,c$ in place of $\eta,\gamma$ in (6)–(12). Put subscripts $a$ and $\infty$ on the pole quantities at the finite and limiting parameters, using in (11) the trace $v=f-e$ at the corresponding edge. Then
$$
\begin{aligned}
 |\theta(a)-\theta_\infty|&\sim K_\infty \exp(-2\kappa_\infty a),\\
 K_\infty&=\frac{2\kappa_\infty C_\infty^2}{L}
 \left(2\ell_\infty+\frac{c_\infty}{2\ell_\infty^{3/2}}\right),
 \qquad L=\lim_{a\to\infty}|m_\theta|>0 .
\end{aligned}\tag{25}
$$
In particular the onset diverges logarithmically as $\eta\uparrow\eta_c$, with the second path's constants,
$$
 a_*(\eta)=\frac{1}{2\kappa_\infty}
             \log\left(\frac{K_\infty}{\eta_c-\eta}\right)+o(1).
$$

No uniformity in $\kappa_\infty\downarrow0$ is asserted. To see that $L$ exists, on the second path apply strong convergence to $\int w^2$ in §8. On the first path the limiting $t$ is below one. The reduced expression (21) has a continuous partial derivative in $t$ as a bounded form, including the exterior form by the bounded inverse argument. Its value on the minimizing pair converges by strong convergence and the cutoff comparison of §8. It equals $-M/p$ on the limiting single-edge displacement, by the same argument as (18) with one edge. In both cases $L$ is finite and positive. Also $C_a\to C_\infty\ge1/2$ by (11) and edge trace convergence. The simple real root varies smoothly by (10), and $0<\kappa_\infty\le0.18$ because the limiting $d$ is positive.

Use the original coordinate $x$ increasing from the center to the edge. We need the leading water contribution to the width derivative. Write $\phi_s(z)=\exp(-\sqrt s\,z)/\sqrt s$. We claim in $L^2$ of depth that
$$
 u_x(0,\cdot)=\frac{C_a\kappa_a}{\sinh(\kappa_a a)}\phi_{\ell_a}
                          +O(\exp(-0.9a)). \tag{26}
$$
Indeed separate the solution with the same end traces and homogeneous Neumann condition at the surface. For $N=(1-\partial_z^2)^{1/2}$ with Neumann realization this lifting is
$\sinh(xN)\sinh(aN)^{-1}f$ by spectral calculus. The lifting has finite energy by the trace extension theorem and minimization, or the cosine transform. Its derivative at zero is $N\sinh(aN)^{-1}f$, of norm $O(\exp(-a))$ since $N\ge1$ and $\|f\|_z$ is bounded.

The remaining field has zero end traces and Neumann data $w$ on top. Its sine coefficients are $w_n\phi_{1+k_n^2}$ by the depth equation. The differentiated series converges absolutely in $L^2$ of depth since $k^2 W(1+k^2)$ is bounded at infinity and $\|\phi_{1+k^2}\|_z=O(|k|^{-3/2})$ there. Its derivative at zero is (9) with the vector function
$$
                         F_u(k)=k^2 W(1+k^2)\phi_{1+k^2}.
$$
Here $F_u(0)=0$ and there is no linear subtraction. Apply the contour in §4 after scalar testing against any unit vector in depth. On the horizontal lines $|k^2W|\le1+|F_w|$ is uniformly bounded along the paths for large $a$, by (7)–(10) and bounded edge traces. The depth norm of $\phi_s$ is integrable along these lines with the same decay at infinity. The pole contributions are the ones for $F_w$ multiplied by $\phi_{\ell_a}$. The uniform norm bound for the remainder proves (26).

By the same uniform bounds, the remainders in (12) are $O(\exp(-0.9a))$ on these paths. Since $\|\phi_\ell\|_z^2=1/(2\ell^{3/2})$, the central derivative formula of §5 gives
$$
 -m_a=\left(2\ell_a+\frac{c_a}{2\ell_a^{3/2}}\right)
          C_a^2\left(\frac{\kappa_a}{\sinh(\kappa_a a)}\right)^2(1+o(1)).
$$
Implicit differentiation first gives $|\theta'(a)|=O(\exp(-\kappa_\infty a))$, since eventually $2\kappa_a>\kappa_\infty$. Integrating and using smooth dependence of the pole gives $a|\kappa_a-\kappa_\infty|\to0$. Thus
$|\theta'(a)|\sim 2\kappa_\infty K_\infty\exp(-2\kappa_\infty a)$.
The derivative has fixed sign along each path. A second integration proves (25), and inversion proves the logarithmic law.

## 10. Soft plates with positive detuning

The matched asymptotic in [1, §11] has a transition on the detuning scale $p^{3/2}$. This gives an explicit leading approximation even when the bounds in (23) are far apart.

**Theorem 6.** For fixed $\nu$ and $p\downarrow0$,
$$
                  \eta_c(p,\nu)\sim 4\nu^4 p^{3/2}. \tag{27}
$$
If $\eta>0$ depends on $p$ and $\eta/(4\nu^4 p^{3/2})\to\rho\in[0,1)$, then
$$
 a_*(p,\nu,\eta)\sim
 \frac{p^{-5/4}}{2\sqrt2\,\nu^2}\,
 \frac{\operatorname{arctanh}\sqrt\rho}{\sqrt\rho} . \tag{28}
$$
Use the continuous value one for the last factor at zero. A limiting ratio above one gives no guided mode for small $p$. At ratio tending to one, (27) alone does not decide existence. Along any such sequence with finite onset, $p^{5/4}a_*$ tends to infinity.

**The comparison form.** We use the slope reduction of [1, §§4–5]. With $g=w'$ in the original coordinate, write $D_0=-\partial_x^2$ on $(0,a)$ with Neumann condition at zero and Dirichlet at $a$. Its form domain consists of $H^1$ functions vanishing at $a$. On that domain let $Y$ have quadratic form
$$
 \langle u,Yu\rangle=\tfrac12\int_{\mathbb R}
 (1+k^2+\sqrt{1+k^2})|\widehat{u_0}(k)|^2\,dk
$$
where $u_0$ is extended evenly and then by zero, with unitary Fourier convention. This auxiliary $u$ is a scalar function of $x$ only. At threshold the infimum of (1) divided by $2p$ over exterior displacements for given $g$ equals
$$
 B(g)-2\nu GJ,\quad
 B(g)=\int_0^a((g')^2+2g^2)\,dx+
 \gamma\langle g,Y^{-1}g\rangle+\eta\langle g,D_0^{-1}g\rangle,
 \qquad G=g(a),\quad J=\int_0^a g .
$$
Here $g$ ranges over all of $H^1(0,a)$. Indeed $(D_0^{-1}g)'=-w$. For the water term, project $\sqrt{1-H}\,w$ orthogonally off the closure of the images of odd exterior variations. In the odd subspace the orthogonal complement consists of odd $h$ with $\sqrt{1-H}\,h$ supported in $[-a,a]$. Each such image is $-u_0'$ by taking the primitive. Conversely the preimage exists for every such derivative since $k^2/(1-1/\sqrt{1+k^2})=1+k^2+\sqrt{1+k^2}$. Its squared norm is $2\langle u,Yu\rangle$, and the pairing with $\sqrt{1-H}\,w$ is $2\langle g,u\rangle$. Taking the projection norm by duality proves the reduction.

Let $C$ now denote the dual Gram matrix of $(J,G)$ for $B$, distinct from the pole coefficient. The maximal ratio of $2\nu GJ$ to $B$ is
$$
                         S=\nu(C_{12}+\sqrt{C_{11}C_{22}}).
$$
As in §2 this follows by diagonalizing a rank-two form. Hence $S>1$ is equivalent to existence. If $S<1$, then with $J=1$ we have $B\ge2/a$ and consequently $m(a,1,\eta)\ge 2(1-S)/a>0$. Increasing $Y$ increases $C$ in positive semidefinite order by the variational definition of the dual norm. We use the comparisons of [1, §§11–12],
$$
 2+D_0\le Y\le 2+\tfrac32 D_0,\qquad
 Y\le 2+1/(4h)+(1+h)D_0,\qquad h=\gamma^{-1/4},
$$
from $\sqrt{1+k^2}\le 1+\min(k^2/2,hk^2+1/(4h))$.

**An exact summation formula.** Temporarily replace $Y$ by $b_0+d_0D_0$ in any of these bounds. For $k=(n+1/2)\pi/a$, $n=0,1,\ldots$, write $g_k$ for the coefficient in the orthonormal cosine basis of $D_0$ and $j_k=(-1)^n\sqrt{2/a}/k$ for that of the constant one. Put
$$
 U(k)=2+\frac{\gamma}{b_0+d_0 k^2}+\frac{\eta}{k^2},
 \quad R=\frac2a\sum_k\frac{U}{k^2+U},\quad
 P=\frac2a\sum_k\frac{1}{k^2+U},\quad
 Q_0=\frac2a\sum_k\frac{1}{k^2(k^2+U)} .
$$
Expand the derivative cost using $g-G$ in the form domain of $D_0$. Completing squares gives
$$
 B(g)=R G^2+\sum_k(k^2+U)\left(g_k-\frac{k^2 j_k G}{k^2+U}\right)^2 .
$$
These coordinates are free. The difference of the indicated shift from $G j_k$ has square-summable $k$-weighted coefficients by the large-$k$ decay, and the residual series is in the form domain. In these coordinates $J$ equals $P G$ plus the pairing of the residual with $j_k$. Thus the comparison Gram matrix has entries
$$
           C_{11}=Q_0+P^2/R,\qquad C_{12}=P/R,\qquad C_{22}=1/R. \tag{29}
$$

**Two length scales.** Suppose $\gamma\to\infty$, $\eta\gamma^{3/2}\to\sigma\ge0$ and $a/\gamma^{5/4}\to A_0\in(0,\infty]$, allowing $A_0=\infty$ only for $\sigma>0$. For all three comparisons, with $d_0\to d_*>0$,
$$
 \frac R{\gamma^{1/4}}\longrightarrow\frac2\pi
 \int_0^\infty \frac{dx}{1+d_*x^4}=\frac{d_*^{-1/4}}{\sqrt2},
 \qquad P=O(\gamma^{-1/4}).
$$
Indeed set $k=\gamma^{1/4}x$. The mesh in $x$ tends to zero. On compact subintervals of $x>0$, $U/\gamma^{1/2}\to 1/(d_*x^2)$ uniformly since $b_0=O(\gamma^{1/4})$. The summand for $R$ is bounded by one and for $x\ge1$ by a constant times $x^{-2}$. Also $k^2+U$ is bounded below by a positive constant times $\gamma^{1/2}+k^2$, using the water term for $k\le\gamma^{1/4}$. These bounds justify passage to the improper integral and the estimate for $P$ by comparison with integrable decreasing tails.

For the two comparisons with $b_0=2$, the long scale instead gives
$$
 \frac{Q_0}{\gamma^{1/4}}\longrightarrow
 F(A_0,\sigma)=\frac{2\tanh(A_0\sqrt{2\sigma})}{\sqrt{2\sigma}} . \tag{30}
$$
Here $F(A_0,0)=2A_0$ and $F(\infty,\sigma)=2/\sqrt{2\sigma}$ for $\sigma>0$. To check this set $A_\gamma=a/\gamma^{5/4}$ and $K=\gamma^{5/4}k=(n+1/2)\pi/A_\gamma$. The portion $k>1$ of $Q_0$ is bounded uniformly by summing $k^{-4}$ with the mesh factor. For $k\le1$, the rescaled sum is
$$
 \frac{2}{A_\gamma}\sum_{K\le\gamma^{5/4}}
 \frac{1}{\gamma^{3/2}\eta+K^2[(k^2+2)/\gamma+1/(2+d_0 k^2)]}.
$$
For finite $A_0$ the summands are dominated by a constant times $(n+1/2)^{-2}$, and the limit is $(2/A_0)\sum_K(\sigma+K^2/2)^{-1}$ at the limiting mesh. This is (30), for example by evaluating the Green function of $-\partial_x^2+2\sigma$ with Neumann and Dirichlet ends at $(0,0)$ on length $A_0$. Indeed its spectral sum has weights $2/A_0$ and the boundary response to unit outward flux is $\tanh(A_0\sqrt{2\sigma})/\sqrt{2\sigma}$. For infinite $A_0$ the sum tends to $(2/\pi)\int_0^\infty(\sigma+K^2/2)^{-1}\,dK$ by uniform convergence on compact intervals and a bound by a constant times $(1+K^2)^{-1}$.

**Returning to the exact water problem.** The two bounds with $b_0=2$ and (29) squeeze the actual $C_{11}/\gamma^{1/4}$ to $F$. Using the lower and the sharper upper bound with $d_*=1$ squeezes $\gamma^{1/4}C_{22}$ to $\sqrt2$. The matrix difference from the lower comparison is positive semidefinite and its diagonal entries are $o(\gamma^{1/4})$ and $O(\gamma^{-1/4})$. Thus its off-diagonal entry is $o(1)$, as is $C_{12}$ by (29). We conclude
$$
                        S^2\longrightarrow \nu^2\sqrt2 F(A_0,\sigma)
 =\frac{\tanh(2\sqrt2\,\nu^2 A_0\sqrt\rho)}{\sqrt\rho},
 \qquad \rho=\frac{\sigma}{4\nu^4},
$$

with the continuous value at zero. For $0<\sigma<4\nu^4$, some finite $A_0$ gives limit greater than one. For $\sigma>4\nu^4$, even $A_0=\infty$ gives limit less than one. If there were a sequence with such a limiting detuning and a guided mode, persistence would allow increasing the widths along it until $A_\gamma\to\infty$, a contradiction. Taking fixed scaled detunings on both sides of $4\nu^4$ proves (27) by Theorem 4. For $\sigma=4\nu^4\rho$ and $0\le\rho<1$, the limiting squared score increases strictly through one at the value of $A_0$ in (28) after removing $p^{-5/4}$. Testing at any two fixed scaled widths bracketing this value and using Theorem 1 proves (28). For $\rho=1$ the limit is below one at every finite scaled width, which proves the last assertion.

**A certified finite example.** Take $p=10,\ \nu=1/2,\ \eta=1/50$. Formula (29) and the two comparisons with $b_0=2$ give
$$
\begin{aligned}
 0.999998&\le S_{d_0=3/2}(8.183)\le 0.999999,\\
 1.000017&\le S_{d_0=1}(8.207)\le 1.000018 .
\end{aligned}
$$
The first is an upper comparison for the true score and the second is a lower comparison. Thus $8.183<a_*<8.207$. In particular the mode persists at every half-width at or above the second test point. Neither comparison uses the soft-limit approximation.

For reproducibility [check_edges.py](check_edges.py) computes the first $N=4096$ terms by rational intervals, enclosing $\pi$ by Machin's formula and alternating series. Write $T=\sum_{n\ge N} k_n^{-2}$ and $U_N=U(k_N)$. The integral test bounds $T$ between $(a/\pi)^2/(N+1/2)$ and that number plus $k_N^{-2}$. For the unscaled sums defining $R,P,Q_0$, the tail of $P$ is between $T/(1+U_N/k_N^2)$ and $T$. The tail of $R$ is between twice this lower bound and $U_N T$, and the tail of $Q_0$ between zero and $T/k_N^2$. These follow from $2\le U(k)\le U_N$ on the tail. Round the summands outward and use integer square roots for the final enclosure.

An independent check in [check_ode.py](check_ode.py) avoids the sums. For each comparison solve for the Riesz representative of $jJ+lG$ with the two coordinate loads. Using $u=(2+d_0D_0)^{-1}g$ and $H_0=D_0^{-1}g$, the weak equations give
$$
 g''=2g+\gamma u+\eta H_0-j,\qquad
 d_0u''=2u-g,\qquad H_0''=-g .
$$
The three initial derivatives vanish, and $g'(a)=l$, $u(a)=H_0(a)=0$. Recover the two Gram columns from $(-H_0'(a),g(a))$. Including the constant load as a seventh coordinate, the first-order system has matrix $M_0$ with $\|a M_0\|_\infty\le26$. The degree-180 Taylor polynomial for the exponential has error bounded in this norm by $26^{181}/(181!(1-26/182))<10^{-40}$. Outward interval operations in the endpoint solve give the same strict inequalities.

## 11. Scope and reproducibility

The result covers the full positive-detuning parameter range of the idealized model in [1]. At $\eta=0$ the isolated pole argument changes and the matched result is already in [1]. Here the width changes at fixed alongshore wavenumber, with the frequency free to adjust. No claim is made about a mode at the threshold itself, different geometries or models with draft or dissipation.

The model, variational criterion, parity count, exclusion through width six and matched and small-detuning results come from [1]. The persistence proof in §§1–5 was developed before we saw Qian's public submission [4]. Both proofs use the center of symmetry and a slow component. Qian works through rational approximations and gives sharper uniform necessary bounds. In particular the upper endpoint $H_2$ of (23) agrees with the universal bound reported there. We use the exact water field, a complex contour and estimates for both central derivatives. Sections 6–10 extend the question to strict frequency monotonicity, a quadratic onset, a fixed-material transition, exponential convergence with leading coefficients and the positive-detuning soft limit. The arguments are independent of the validity of [4]. No priority claim is intended.

This manuscript was prepared with AI assistance. The supporting script [verify.py](verify.py) checks scalar inequalities by exact arithmetic and polynomial identities by finite-grid interpolation. The finite-width signs are certified by two independent methods described in §10. The floating-point diagnostics [check_modes.py](check_modes.py) and [check_limits.py](check_limits.py) test the interior transform, the Robin expansion and the soft-limit estimates. These scripts check parts of the derivation. The argument for all parameters is analytic and requires expert review. The supplementary programs are not official checkers.

## References

1. Xinglang Zhang and Zhiqing Cui, [Can widening a floating elastic strip switch off an antisymmetric guided wave?](https://github.com/OpenRSI-Foundation/physics-commons/issues/8626), Physics Commons PC-90963. See the [fixed technical note](https://github.com/DelicateNorman/ice-strip/blob/2195ca46b6c7ba6ada233d38b46ed7774d8d4cfe/proof.md) for the earlier results and model derivation.
2. R. Porter, [Trapping of waves by thin floating ice floes](https://doi.org/10.1093/qjmam/hby014), Quarterly Journal of Mechanics and Applied Mathematics 71 (2018). Physical background.
3. L. D. Zeng, A. A. Korobkin, B. Y. Ni and Y. Z. Xue, [Flexural-gravity waves in ice channel with a lead](https://doi.org/10.1017/jfm.2021.335), Journal of Fluid Mechanics (2021). A related geometry.
4. Qingyun Qian, [Global persistence of the antisymmetric guided wave along a widening floating elastic strip](https://github.com/OpenRSI-Foundation/physics-commons/issues/9207), Physics Commons submission. Comparison based on the [fixed manuscript](https://github.com/QingyunQian/OpenProblemHunter/blob/3b7c6d4c1501613d0b021fcfde1fe5c2387e4773/problems/PC-90963-floating-strip-guided-wave/proof.md).
