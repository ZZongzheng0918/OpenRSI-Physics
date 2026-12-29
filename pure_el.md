# Uniform velocity defect for a repeated stationary stroke

**Claim.** Use [the pure-translation estimates](pure.md) and [the second calibration](trial_energy_rho.md) at full cost below $0.026935$, on the half-period $[0,\tau]$, $\tau=\pi/4$. Suppose $DJ+\lambda D x(T)=0$ with $2.2\le\lambda\le3.3$. Assume throughout that
$$
 |s|\le.104,\quad |d|\le.240,\quad s^2+(d/2.324)^2\le.112^2,\quad
 |\theta|\le.26,\quad |y|\le.09 .
$$
Here $y$ is the physical midpoint's lateral displacement. Then
$$
 \boxed{\ \|d-.28583\dot s\|_\infty<.073\ } .
$$
The multiplier convention uses the original full cost and the signed **physical** horizontal displacement. All decimals denote exact rationals.

## 1. Derivative norms from the calibrated residual

Write $a=.28583$, $b=.05293$, $k=8a$, $l=8b$, $r_1=s+b\dot d$, $r_2=d-a\dot s$. All $L^2$ norms in this lemma use the unnormalized integral. From [pure.md](pure.md) and [the second calibration](trial_energy_rho.md),
$$
 E=\int (r_1^2+r_2^2)<.000144,\quad
 \rho=\sqrt{E/\tau}<.0135,\qquad .0685<S<.0795.
$$
The first harmonic of $s,d$ has absolute coefficient at most $S+\sqrt2\rho/(2k)$ and $kS+\sqrt2\rho/2$ respectively. At $n\ge2$, the Fourier inversion there shows that the squared velocity norm of each component, divided by the residual energy in that mode, is bounded by
$$
 (8n)^2(1+n^2 h^2)/(n^2kl-1)^2,\qquad h=l,\ k
$$
respectively. This decreases with $n$, by dividing numerator and denominator by $n^4$. Thus
$$
 \|\dot s\|_2<.430,\qquad \|\dot d\|_2<1.011.
 \tag{1}
$$
For instance the squared bound for $\dot s$ follows from
$8\pi(.0795+1.415\cdot.0135/(2k))^2+
 256(1+4l^2)\cdot.000144/(4kl-1)^2$.
These two estimates require no multiplier hypothesis.

## 2. Euler–Lagrange equation and cancellation

Let $z=(s,d)$, $v=\dot z$, and
$$
 M=D^2/\kappa=\begin{pmatrix}A&B\\B&C\end{pmatrix},
 \qquad (m,n)=(1,0)M^{-1}.
$$
The effort integrand is $|z|^2+2z^TL^TDv/\kappa+v^TMv$ in [the cost proof's conventions](proof.md). Write $F$ here for the curvature **in $(s,d)$ coordinates**, i.e. $-2$ times the original-angle coefficient of [endpoint.md](endpoint.md). Define
$$
 \beta=\operatorname{curl}(z^T L^T D/\kappa)
       +\tfrac{\lambda}{2}(\cos\theta\,F_x-\sin\theta\,F_y+yF_\theta)
$$
where $\operatorname{curl}(h)=\partial_s h_d-\partial_d h_s$. The term in parentheses is $(\operatorname{Ad}_{g(t)}F)_x$. The terminal lateral displacement vanishes, so the forward variation is exactly the horizontal component of the right-trivialized variation in (1) of the endpoint proof. Applying the multiplier identity on supported variations gives
$$
 M\dot v=z+\beta(\dot d,-\dot s)^T-\binom{Q_s(v)}{Q_d(v)},
$$
where
$$
\begin{aligned}
 Q_s&=\tfrac12 A_s\dot s^2+A_d\dot s\dot d+(B_d-\tfrac12 C_s)\dot d^2,\\
 Q_d&=(B_s-\tfrac12 A_d)\dot s^2+C_s\dot s\dot d+\tfrac12 C_d\dot d^2 .
\end{aligned}
$$
Subscripts on the metric entries denote derivatives. These formulas result from differentiating $Mv$ and subtracting $\tfrac12\nabla_z(v^TMv)$ with velocity fixed. Regularity and periodicity are justified in [phase.md](phase.md). The skew term does no work, giving constant mechanical energy $v^TMv-|z|^2$ by the scalar product with $v$.

Take the first row of the inverse equation and substitute $d=r_2+a\dot s$. Add and subtract $r_1/a$ to obtain the exact identity
$$
 \dot r_2=-r_1/a+c_1s+c_2r_2+c_s\dot s+c_d\dot d+G(v),
 \tag{2}
$$
where
$$
 c_1=1/a-am,\quad c_2=-an,\quad c_s=an(\beta-a),\quad
 c_d=1+b/a-am\beta,\quad G=a(mQ_s+nQ_d).
$$
This isolates the cancellation between the leading oscillatory velocity and acceleration terms.

## 3. Certified local constants

On the stated domain [pure_el.py](pure_el.py) verifies the following inequalities:
$$
\begin{gathered}
 .96\,\mathrm{diag}(a^2,b^2)\prec M\prec1.13\,\mathrm{diag}(a^2,b^2),\\
 |c_1|<.12,\qquad |c_2|<.85,\qquad
 (c_s/.110)^2+(c_d/.248)^2<1,\\
 |G(v)|\le .12\,\dot s^2+.019\,\dot d^2 .
\end{gathered} \tag{3}
$$

The interval variables are $U=p+q$, $V=p-q$ for the joint half-angle tangents of [pure.md](pure.md). Each tangent has magnitude below $.15$ by the shape bound. Since the derivative of arctangent is in $[1/1.0225,1]$, the mean value theorem for the sum and difference puts $s$ in $U/[1,1.0225]$ and $d$ in $V/[1,1.0225]$, with the quotients interpreted as intervals. Thus $|U|\le.107$, $|V|\le.246$. Only boxes proved outside the shape ellipse are discarded. The bounds used for $\cos\theta,\sin\theta$ are $[.9662,1]$, $[-.26,.26]$.

All numerator polynomials are formed exactly in $p,q$ and re-expressed by $p=(U+V)/2$, $q=(U-V)/2$. Let $g$ be the positive common denominator of the resistance $D=N/g$. The derivative numerators are $g\partial_i N-N\partial_i g$. The determinant denominator of the connection is $2g/3$. Consequently the original-angle curvature numerator from [endpoint.md](endpoint.md), before removing factors, is scaled by $-9/4$ to obtain the $(s,d)$ curvature with denominator $g^2$. For $D$ entries $X,Y,Z$ in upper-triangle order, the curl in $\beta$ is
$$
 \big[.6(X+Z)+(s-.6d)(Y_s-X_d)+(.6s+d)(Z_s-Y_d)\big]/\kappa .
$$
Interval endpoints are integers in units of $10^{-12}$, with outward rounding for every product and positive-denominator reciprocal. The weighted sum of squares involving $c_s,c_d$ is convex in $\beta$, so testing both endpoints of its enclosing interval for the same box suffices. The last inequality in (3) tests both signs by positive definiteness of diagonal majorants. Recursive bisection alternates $U,V$ and fails if a leaf cannot be certified. The [results](pure_el_results.txt) record the full cover count.

## 4. Energy and a periodic variation estimate

By (2) of [pure.md](pure.md), the average squared norm contributed by the first harmonic is at least
$$
 L_*=(1+k^2)(.0685)^2/2-
          (k-1/k)(.0795)(1.415)(.0135)/2.
$$
Here the mixed term has been bounded below using $|w_1|\le\sqrt 2\,\rho$. The other modes contribute nonnegatively. Therefore the constant energy obeys
$$
 v^TMv-|z|^2\le
 1.13(a^2\cdot.430^2+b^2\cdot1.011^2)/\tau-L_* .
$$
Adding $.104^2+.240^2$ gives $v^TMv<.0835$ pointwise. By (3) and weighted Cauchy–Schwarz,
$$
 \|G\|_2^2\le
 \frac{.0835}{.96}
 \left[\left(\frac{.12\cdot.430}{a}\right)^2+
       \left(\frac{.019\cdot1.011}{b}\right)^2\right]
 <.122^2 .
$$
Indeed square the diagonal majorant by pairing $(a\dot s,b\dot d)$ with $(.12\dot s/a,.019\dot d/b)$. Similarly $\|c_s\dot s+c_d\dot d\|_2<.256$ and $\|s\|_2<.093$.

For a periodic scalar function the maximum minus the minimum is at most half the total variation. Apply this to $r_2^2$ and bound its minimum by its average. Using (2), $\int |r_1r_2|\le E/2$, and $\|r_2\|_2\le\sqrt E<.012$ gives
$$
 \max r_2^2\le \rho^2+\int |r_2\dot r_2|
 \ \le\ .0135^2+.000144\left(.85+\frac1{2a}\right)
     +.012(.256+.122+.12\cdot.093)<.073^2 .
$$
This completes the uniform estimate. The script checks the scalar comparisons with rational arithmetic using $333/106<\pi<355/113$.
