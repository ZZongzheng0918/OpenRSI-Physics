# A shear estimate on the logarithmic cylinder

Zongzheng Zhang, Tsinghua University  
Further research on [PC-90962](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605)

For a bounded open convex section $\Omega$ of area $\pi$, write
$B$ for the unit disk, $P(\Omega)$ for perimeter, and
$Q_\Omega=\int_\Omega u$, where $(-\Delta+i\omega)u=1$ with
zero Dirichlet data. Set $k=\sqrt\omega$ and $d=P(\Omega)/(2\pi)-1$.

**Theorem.** Every nondisk satisfies $|Q_\Omega|<|Q_B|$ under
any one of the following conditions.
$$
 \begin{array}{ll}
 d\le0.00004 &\text{at every frequency},\\
 \omega\ge950000 &\text{for every convex section},\\
 k\ge28 &\text{under the graph condition (Cyl1) below}.
 \end{array}
$$
The graph condition requires an origin about which the radial function
is $e^{h(\theta)}$ and
$$
 h_1=h_{-1}=0,\qquad
 \|h\|_\infty\le0.012,\qquad \|h'\|_\infty\le0.12 .                \tag{Cyl1}
$$
Here $h_m=\langle h e^{-im\theta}\rangle$ with angular average
$\langle\cdot\rangle$. Section 6 proves the conversion from perimeter.
The graph test itself only needs a star-shaped Lipschitz graph of
area $\pi$ satisfying (Cyl1).

The change of variables needs **no radial smoothing**.
In the trial energy one angular derivative cancels exactly. Bounding
the two terms in that cancellation separately would introduce
a full angular derivative at arbitrarily high modes. We retain the
linearized response and estimate the residual it leaves.

## 1. Bounds for the disk solutions

Use $k\ge28$, $s=ik^2$, $z=e^{i\pi/4}k$, $t=-\log\rho$ and
$$
 V_n(t)=I_n(z e^{-t})/I_n(z),\quad D_n=-V_n'(0),\quad
 A=\frac{D_2+2}{D_1+1}=\frac{\pi D_0^2}{s^2 Q_B}.
$$
Here $n$ is a nonnegative integer. These are the modes of
[the disk stability proof](proof.md), with differential equation
$-V_n''+(n^2+s e^{-2t})V_n=0$. Write
$$
 R_n=\operatorname{Re}D_n,\qquad
 I_n^*=\int_0^\infty e^{-2t}|V_n|^2dt=\operatorname{Im}D_n/k^2,
 \qquad S_n=\int_0^\infty|V_n|^2dt\quad(n\ge1).
$$
We will use
$$
 \begin{gathered}
 |A-1|\le0.048,\quad 0.98k\le |D_0|\le1.01k,\quad k I_0^*\le0.72,\\
 0.687\le R_1/k\le0.708,\qquad k I_1^*\le0.71,\quad k S_1\le0.76,\\
 k I_n^*\le0.77,\qquad k S_n\le0.83\quad(n\ge2).
 \end{gathered}                                                 \tag{Cyl2}
$$
Use the phase estimate in [the explicit window proof](explicitwindow.md)
and $|D_0-z+1/2|\le0.225/k$ in [the perimeter estimate](innerband.md).
By $D_1=s/D_0-1$ we have
$$
 |D_1-z+1/2|\le
 (1/4+0.225(k+1/2)/k)/(k-1/2-0.225/k)<0.5/k.
$$
For $n\ge1$ put $\lambda_n=\sqrt{n^2+ik^2}$ in the first quadrant,
$a_n=\operatorname{Re}\lambda_n$. Improve the bound
$|D_n-\lambda_n|\le4$ in §3 of the disk stability proof by applying
Cauchy–Schwarz to the very same Wronskian, retaining $V_n$.
$$
 |D_n-\lambda_n|\le
 k^2\sqrt{\frac{I_n^*}{a_n(a_n^2-1)}}\le1.56 .
$$
Indeed $k I_n^*\le1/\sqrt2+4/k$ initially and $a_n\ge k/\sqrt2$.
This proves the stated $I_n^*$ estimates.

For the remaining estimates, use the positive series from §3
of the disk stability proof, writing $|V_n|^2=\sum_j c_j e^{-2\alpha_j t}$
where $\sum c_j=1$, $c_j\ge0$, $\alpha_j=n+2j$.
Then $S_n\ge1/(2R_n)$ by Jensen, since
$\sum c_j\alpha_j=R_n$. Also
$\sum c_j\alpha_j^2=(n^2+|D_n|^2)/2$ by the equation at zero.
By the successive coefficient ratio there,
$$
 \begin{aligned}
 S_n-I_n^*&=\sum_{j\ge0}\frac{c_j}{2\alpha_j(\alpha_j+1)}\\
 &\le\frac{2}{k^4}\sum_{j\ge1} c_j\frac{\alpha_j^3}{\alpha_j-2}
 \le\frac{2}{k^4}\left(\frac{n^2+|D_n|^2}{2}+2R_n+12\right).
 \end{aligned}
$$
In fact the multiplier after shifting one index is
$2(\alpha_j^2-n^2)\alpha_j/(k^4(\alpha_j-2))$.
For $n=1$ substitute $|D_1|\le1.02k$ and $R_1\le0.708k$.
For $2\le n\le0.61k$ use $|D_n|\le1.09k$ by the improved Wronskian
and $k I_n^*\le1/\sqrt2+1.56/k$. Above $0.61k$ simply use
$S_n\le1/(2n)$. This proves (Cyl2).

## 2. A projected coefficient for each mode

Set $b_n=\operatorname{Re}((A/|A|)(D_n-D_1))$.
We claim, for all $n\ge2$,
$$
 b_n\ge\begin{cases}
 0.26(n^2-1)/k & n\le1.05k,\\
 0.998n-0.745k & n\ge1.05k .
 \end{cases}                                                     \tag{Cyl3}
$$
For the second bound use $|\sin(\arg A)|\le0.048$ by (Cyl2),
$R_n\ge n$, and $|\operatorname{Im}(D_n-D_1)|\le0.77k$.
For the first bound when $k\ge128$, use §1 of the explicit window
proof, including $|A-1|\le0.009$ and
$$
 \left|\frac{D_n-D_1}{n^2-1}-\frac1{\lambda_n+\lambda_1}\right|
 \le6/k^2 .
$$
Here $|\lambda_n+\lambda_1|/k\le2.223$ by the restriction on $n$.
The coefficient $(1/\sqrt2-0.009-1.009\cdot2.223\cdot6/128)/
(2.223\cdot1.009)$ exceeds 0.26.

For $28\le k\le128$ run [the verifier](verify_cylinder.py) with
[the disk recurrence](verify_hessian.py) and Python 3.10 or later.

    python -I -B verify_cylinder.py

Use exactly the proof of §1 of [the finite coefficient test](bridge.md)
for the lower numerator of $\operatorname{Re}(A(D_n-D_1))$.
On $i/4\le k^2\le(i+1)/4$ test through $n=135$, skipping a mode
only if $1600n^2>441(i+1)$. The new test is that this real part
exceeds $0.273(n^2-1)/k_0$ with
$k_0=\lfloor\sqrt{2500i}\rfloor/100$. It uses only integer
multiplication after clearing denominators. Since $k_0\le k$,
$0.273/1.048>0.26$ and $135>1.05\cdot128$, this completes (Cyl3).
The [recorded run](verify_cylinder-output.txt) covers all 62,400 cells.

Two consequences for $n\ge2$ are
$$
 \frac{0.78}{k}\le b_n,\qquad
 |D_n-D_1|\le\min(4b_n,0.8n^2/k).                                \tag{Cyl4}
$$
Indeed the Wronskian gives $|D_n-D_1|\le(n^2-1)\sqrt{S_n S_1}$,
and $\sqrt{0.83\cdot0.76}<0.8$. For $n\ge1.05k$ use also
$|D_n-D_1|\le (b_n+0.048\cdot0.77k)/0.998+0.77k$
and $b_n\ge0.3029 k$.

## 3. Estimating the first response

Use the norm in $dt$ on $0<t<\infty$. Let $P=e^{-t}V_1=-V_0'/D_0$
and $W_n=P-V_n$. We prove for $n\ge2$
$$
 n\|V_n\|\le2.08\sqrt{b_n},\quad
 \|W_n'\|\le1.14\sqrt{b_n},\quad
 k\|e^{-t}W_n\|\le1.79\sqrt{b_n}.                                 \tag{Cyl5}
$$
The first estimate follows from (Cyl2)–(Cyl3) for $n\le1.05k$,
and $n^2S_n\le n/2$ above that threshold.

Split $W_n$ as $P-V_1$ plus $D=V_1-V_n$. For $\chi=1-e^{-t}$,
test the equation for $V_1$ against $\chi^2\overline{V_1}$. Taking
real and imaginary parts gives
$$
 \|(\chi V_1)'\|^2+\|\chi V_1\|^2=I_1^*,\qquad
 k^2\|e^{-t}\chi V_1\|^2\le2\sqrt{I_1^*}\|(\chi V_1)'\|\le2I_1^*.
$$
The imaginary estimate uses that adding $\chi' V_1$ to $\chi V_1'$
in the mixed product does not change its imaginary part.

Write $L_j=-\partial_t^2+j^2+s e^{-2t}$. Since
$L_1D=(n^2-1)V_n$ and $L_n D=(n^2-1)V_1$, the average equation
tested against $\bar D$ gives
$$
 \begin{aligned}
 \|D'\|^2+\tfrac12(n^2+1)\|D\|^2
    &=\tfrac12(n^2-1)(S_1-S_n),\\
 k^2\|e^{-t}D\|^2&\le(n^2-1)\sqrt{S_1(S_1-S_n)} .
 \end{aligned}                                                  \tag{Cyl6}
$$
In the second line use either equation's imaginary part and
$\|D\|^2\le S_1-S_n$. Alternatively put $X=k\|e^{-t}D\|$.
By (6) of the disk stability proof
$\|e^t V_n\|^2\le3 I_n^*$. Testing $L_1D$ gives
$$
 \|D'\|^4+X^4\le M^2 X^2,\qquad
 M=1.53(n^2-1)k^{-3/2}.
$$
Thus $\|D'\|\le M/\sqrt2$ and $X\le M$.

Here are explicit checks of the constants after the triangle inequality.
Put $x=n/k$ and $r_n=R_n/k$. By §1,
$r_n\le\sqrt{(x^2+\sqrt{x^4+1})/2}+0.056$.
For $x\le1.05$ the upper bounds for
$\|W_n'\|/\sqrt{b_n}$ and $k\|e^{-t}W_n\|/\sqrt{b_n}$
are obtained by adding respectively
$$
 \frac{(\sqrt{0.71},\sqrt{1.42})}{\sqrt{0.26(n^2-1)}}
$$
to either of the following pairs, where $H=0.76-1/(2r_n)$:
$$
  \frac{1.53x}{\sqrt{0.26}}(1/\sqrt2,1),\qquad
  \frac1{\sqrt{0.26}}(\sqrt{H/2},(0.76H)^{1/4}).
$$
Use the first pair for $2\le n\le4$, bounding $x\le n/28$ for
each index separately. Use the second for $5\le n\le14$ with
$r_n\le0.86$ and for $n\ge15$ with $r_n\le1.20$.

For $1.05\le x\le2.4$ use $r_n\le2.47$ and
$n/\sqrt{k b_n}\le1.92$ by checking $x^2/(0.998x-0.745)$
at both ends. Thus it suffices to add
$(\sqrt{0.71},\sqrt{1.42})/(28\sqrt{0.3029})$
to $1.92(\sqrt{H/2},(0.76H)^{1/4})$.

For $x\ge2.4$, $r_n\le x+0.07$ by
$\sqrt{(x^2+\sqrt{x^4+1})/2}\le x+1/(8x^3)$.
Therefore $\|V_n'\|^2/k=r_n-n^2 S_n/k\le x/2+0.105$ by Jensen.
Integration by parts against $V_1''$ gives
$$
  \|D'\|^2/k\le x/2+0.105-0.687+2.01/x .
$$
Indeed $\int V_1'\overline{V_n'}=D_1-\int(1+s e^{-2t})V_1\overline{V_n}$,
the last integral has modulus at most $(1+k^2)/(n+1)$ by the
positive series, and $\|V_1'\|^2\le R_1$. The displayed upper
bound is less than $0.9(0.998x-0.745)$ by subtraction at 2.4 and
monotonicity of the difference. For the other estimate use simply
$X\le(\sqrt{0.71}+\sqrt{0.77})\sqrt k$. Adding the same first
pair as for $1.05\le x\le2.4$ to the normalized bounds proves (Cyl5).

For $n=0$, $W_0$ has zero trace and $L_0W_0=2P'$ with
$P'=-s e^{-2t}V_0/D_0$. Testing against $\overline{W_0}$ as
in the estimate with $M$ gives
$$
 \max(\|W_0'\|,k\|e^{-t}W_0\|)\le 2k\sqrt{I_0^*}/|D_0|
                                \le 1.74/\sqrt k .              \tag{Cyl7}
$$
Also $|D_0-D_1|\le0.725/k$ by the bounds in §1.

## 4. A stationary trial in sheared coordinates

Write the physical radius as $\exp(h(\theta)-t)$. This is a radial
bi-Lipschitz deformation of the disk, fixing the origin.
Integrate in $dt\,d\theta/(2\pi)$ below and put $j=e^{2h}$.
The pulled-back bilinear energy divided by $2\pi$ is
$$
 a_h(y,v)=\int\left[y_t v_t+(y_\theta+h'y_t)(v_\theta+h'v_t)
                     +s e^{-2t} j yv\right].
$$
Use the zero-trace energy norm
$\|v\|_E^2=\int(|v_t|^2+|v_\theta|^2+k^2 e^{-2t}|v|^2)$.
These spaces are the disk Sobolev spaces in polar coordinates.
The stationary function $y_h$ is the pullback of $1-su$, with
trace one at $t=0$. Testing against $y_h-1$ gives
$$
 \mathcal L_h=a_h(y_h,y_h),\qquad
 Q_\Omega=\pi/s-2\pi\mathcal L_h/s^2 .
$$
Set $y_0=V_0$ and use the zero-trace first response
$$
 w=D_0\sum_{m\in\mathbb Z}W_{|m|}(t)h_m e^{im\theta}.
$$
Then for zero-trace tests,
$$
 a_0(w,v)=-\int (h' y_0' v_\theta+2s e^{-2t}h y_0 v).
$$
This follows by $L_n W_n=2P'+n^2P$, $D_0P=-y_0'$.
For general Lipschitz $h$ this calculation follows by $H^1$
Fourier approximation and bounded inversion. Crucially the angular
term in the gradient of the trial $y_0+w$ is $B+h'w_t$, with
$$
 B=w_\theta+h'y_0'=-D_0\sum_m im V_{|m|}(t)h_m e^{im\theta}.
$$
The part containing $P h'$ cancels, even when the Fourier support
is unbounded.

Write $\mathcal B=\sum_{|m|\ge2}b_{|m|}|h_m|^2$ and
$T=|D_0|\sqrt{\mathcal B}$. This is positive for a nondisk in (Cyl1).
Area gives $\langle j\rangle=1$, so Taylor's theorem implies
$$
 |h_0|\le e^{0.024}\langle h^2\rangle,\qquad
 |h_0|^2\le0.00016\sum_{|m|\ge2}|h_m|^2
            \le0.00021 k\mathcal B .
$$
The second estimate uses $\langle h^2\rangle\le0.012^2$
and the absence of the first harmonic. By orthogonality,
(Cyl2), (Cyl4), (Cyl5) and (Cyl7) give, with the just specified
normalized integral,
$$
 \begin{gathered}
 \|B\|_2\le2.10T,\quad \|w_t\|_2\le1.15T,\quad
 \|k e^{-t}w\|_2\le1.80T,\qquad
 \|k e^{-t}h y_0\|_2\le1.04T .
 \end{gathered}                                                 \tag{Cyl8}
$$
For the last bound the squared ratio is at most
$0.72(1/0.78+0.00021)/0.98^2$. In the middle two bounds the
constant mode costs at most $1.74^2\cdot0.00021$ in the squared ratio.

## 5. The quadratic term and the exact residual

In $a_h(y_0+w,y_0+w)-\mathcal L_0$ the term in $(j-1)y_0^2$
integrates to zero by area, and $a_0(y_0,w)=0$. The remaining
quadratic expression is
$$
 \mathcal Q=\int\left[w_t^2+B^2+s e^{-2t}(w^2+4h y_0 w)\right]
          =D_0^2\sum_m(D_{|m|}-D_1)|h_m|^2.                     \tag{Cyl9}
$$
To check the last equality, a single absolute mode $n$ after division
by $D_0^2$ has coefficient
$$
 \int_0^\infty\left[(P'-V_n')^2+n^2 V_n^2+
       s e^{-2t}(P-V_n)^2-4P'(P-V_n)\right]dt .
$$
The pure $V_n$ energy is $D_n$. The cross gradient and mass integral
$\int(P' V_n'+s e^{-2t}P V_n)$ equals $-P'(0)+2\int P'V_n$
since $L_0 P=2P'$. The same identity with $V_n$ replaced by $P$
gives the pure $P$ energy. Substitution, using $\int P'P=-1/2$
and $P'(0)=-1-D_1$, gives $D_n-D_1$. This calculation also includes
the constant mode. All products here are bilinear.

Write $\delta=0.12$ and $H=0.012$. The remaining trial terms are
$$
 \int \left[
   2h'B w_t+(h')^2 w_t^2+
   s e^{-2t}\left((j-1)w^2+2(j-1-2h)y_0w\right)\right].
$$
Their modulus, divided by $T^2$, is at most
$$
 \begin{aligned}
 &2\delta\cdot2.10\cdot1.15+\delta^2\cdot1.15^2\\
 &\quad +2H e^{2H}(1.80^2+2\cdot1.04\cdot1.80)<0.771 ,
 \end{aligned}
$$
by (Cyl8) and $|j-1-2h|\le2He^{2H}|h|$.

The residual $\ell(v)=a_h(y_0+w,v)$ for zero-trace $v$ equals
$$
 \int\left[
 h'(B+h'w_t)v_t+h'w_t v_\theta+
 s e^{-2t}\left((j-1)w+(j-1-2h)y_0\right)v\right] .
$$
This follows by subtracting the first response equation. Thus
$$
 \|\ell\|_{E^*}^2/T^2
 \le\delta^2\left((2.10+1.15\delta)^2+1.15^2\right)
       +\left(2H e^{2H}(1.80+1.04)\right)^2 .
$$
For $e=y_h-y_0-w$ stationarity gives $a_h(e,v)=-\ell(v)$, and
the correction from trial to stationary energy is $-a_h(e,e)$.
Coercivity follows by taking the real part after multiplying the
conjugate-test identity by $e^{-i\pi/4}$. The gradient part of
the unrotated form is bounded below by $1-\delta$ times the
undeformed gradient energy, since the mixed term costs at most
$\delta$ times that energy. Also $j\ge e^{-2H}\ge1-\delta$.
Hence
$$
 |a_h(e,e)|/T^2\le\frac{\sqrt2}{1-\delta}\|\ell\|_{E^*}^2/T^2
                    <0.155 .
$$
The total error relative to (Cyl9) is below $0.926 T^2$.

Let $Z=1-Q_\Omega/Q_B$. Dividing by $2|A|$ gives
$$
 \frac{Z}{2|A|}=\frac{A}{|A|}
        \sum_m(D_{|m|}-D_1)|h_m|^2+\mathcal R,\qquad
 |\mathcal R|\le0.926\mathcal B .
$$
By (Cyl7) and the bound on $h_0$, the absolute constant mode cost
is below $0.001\mathcal B$. By (Cyl4),
$\operatorname{Re} Z\ge 2|A|\cdot0.073\mathcal B$,
$|Z|\le2|A|\cdot5\mathcal B$ and
$\mathcal B\le0.8\delta^2/k$. Since
$25\cdot1.048\cdot0.8\delta^2/28<0.073$, we have
$2\operatorname{Re}Z>|Z|^2$. This proves the graph test.

## 6. A center and a slope bound from perimeter

Suppose $0<d\le0.00004$. Use the Steiner point as initial center,
so the support function $H=r+\eta$, $r=1+d$, has no first harmonics.
Let $D=r^2-1$. The support-function identities of §2 of the perimeter
estimate give
$$
 \sum_{|n|\ge2}(n^2-1)|\eta_n|^2=D,\qquad
 \|\eta\|_\infty\le\sqrt{3D/2},\qquad
 1-\epsilon\le H\le1+\epsilon,\quad
 \epsilon=d+\sqrt{3D/2}\le0.011 .
$$
For general convex sections these follow by smooth circular
convolution, preserving $H''+H\ge0$ in distributions, and by
area continuity and $H^1$ convergence.

First we show $\|H'\|_\infty\le0.116$. At a differentiability
point with $H'=v>0$ the derivative at forward distance $t$
is at least $v-Mt$ almost everywhere, with $M=1.011$, by the
distributional bound on $H''$. Use the reverse direction for a
negative value. We have $v\le M$ since the section lies in $MB$.
With $\phi=(v-Mt)_+$ on $0\le t<2\pi$ and the starting point
as angular origin, write $Y=\langle\phi^2\rangle=v^3/(6\pi M)$.
Then
$$
 Y^2\le\langle H'\phi\rangle^2
 \le D\sum_{|n|\ge2}\frac{n^2|\phi_n|^2}{n^2-1}
 \le D(Y+\tfrac12\langle\phi\rangle^2).
$$
For the last inequality use Parseval, $|\phi_n|\le\langle\phi\rangle$
and $\sum_{|n|\ge2}(n^2-1)^{-1}=3/2$.
Thus $v^3\le6\pi M D(1+3v/(16\pi M))$ by
$\langle\phi\rangle=v^2/(4\pi M)$. Substituting first $v\le M$
and then $v\le0.12$ gives $v\le0.116$.

We now change center to kill the first harmonic of the **logarithm**
of the radial function. At the Steiner point denote the radial
function by $R$. We have $1-\epsilon\le R\le1+\epsilon$, $R\le H$
in each direction, and $\langle R-1\rangle=-\langle(R-1)^2\rangle/2$
by area. Consequently
$$
 |\langle e^{i\theta}\log R\rangle|
 \le \langle H-R\rangle+
          \frac{\epsilon^2}{2(1-\epsilon)^2}
 \le d+\frac{\epsilon^2}2+\frac{\epsilon^2}{2(1-\epsilon)^2}
 \le4.2d .
$$
Use $\epsilon^2\le3.03d$. For a center $p$ near zero let $R_p$
be its radial function and define $U(p)=\int_\Omega |x-p|^{-1}dx$.
Then
$$
      \nabla U(p)=\int_0^{2\pi} e^{i\theta}\log R_p(\theta)\,d\theta
$$
in planar vector notation. Indeed, subtract a fixed disk centered
at the point of differentiation and contained in the section.
That disk's potential is differentiable there with zero gradient,
as follows by integrating its radial function for nearby centers.
The remaining integral can be differentiated directly, giving the
formula.

For $|p|\le10d$ subtract instead the potential of the original
unit disk. The difference of gradient fields is Lipschitz there
with constant at most $8\pi\epsilon/(1-\epsilon-10d)^3<0.10\pi$,
by differentiating on the annulus and using the operator norm
$2/|x-p|^3$ of the Hessian. For the unit disk,
$\log R_p=\tfrac12\log(1-|p|^2)-
\operatorname{arsinh}(p\cdot e^{i\theta}/\sqrt{1-|p|^2})$.
The disk gradient points toward zero with magnitude at least
$\pi |p|$, since the derivative of the latter inverse hyperbolic
sine with respect to $p\cdot e^{i\theta}$ at fixed $|p|$ is at
least one. On $|p|=10d$ the full gradient points inward as
$8.4d+0.10\cdot10d<10d$. An interior maximum therefore gives
the desired center.

For this center the radius is within $\epsilon+10d$ of one, so
$\|\log R_p\|_\infty\le0.012$. In each supporting direction the
tangential component of a contact point relative to the original
center lies between the one-sided support derivatives. This follows
by taking difference quotients in the support inequality, and
also bounds the component at any point of a flat side. Consequently
the tangent of the angle between the new radius and any supporting
normal is bounded in absolute value by
$$
              \frac{0.116+10d}{1-\epsilon-10d}<0.12 .
$$
At differentiability points this is the absolute logarithmic radial
slope. The radial function is Lipschitz by the inner disk bound
and convexity. Thus (Cyl1) holds.

For $k\le28$ and $d\le0.00004$ use $\omega d\le0.03136<0.05$
and the perimeter consequence of (G5) in
[the resonance estimate](gapbounds.md). Finally if $\omega\ge950000$
and $d>0.00004$, then $\omega d>38$ and (IB1) applies.
This proves both remaining assertions.
