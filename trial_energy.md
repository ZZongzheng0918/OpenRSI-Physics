# A first-integral lower bound and strict nonvanishing of the velocity

Assume a common minimizer and use [the shape calibration](trial_energy_rho.md) and [the Fourier estimates](pure.md). With $z=(s,d)$, $D$ the shape resistance and $\kappa=34/25$, the following statements hold at every time:

$$
 e=\frac{|D\dot z|^2}{\kappa}-|z|^2>-.001785,\qquad
 \frac{|D\dot z|^2}{\kappa |z|^2}>.32,\qquad
 |z|>.04968,\qquad |\dot z|>.091.
$$

In particular every heading return must be a crossing by the [contact lemma](phase.md).

## First integral and kinetic form

For any smooth compactly supported timing perturbation the shape follows the same oriented path. Its endpoint is unchanged, since the physical connection is linear in the velocity. The cost is stationary under such reparametrizations. For the integrand $F=|z+L^\top D\dot z/\kappa|^2$, the corresponding first variation gives $(\dot z\cdot F_{\dot z}-F)'=0$. The velocity-linear term cancels. Since $LL^\top=\kappa I$, this is the constancy of $e$.

On the tangent domain $|p|,|q|\le.15$, $|p+q|\le.11$, $|p-q|\le.25$ proved in [the calibration](trial_energy_rho.md), the exact checker establishes

$$
 D^2/\kappa\succeq\operatorname{diag}(.94a^2,b^2),\quad
 D\preceq.36I,\qquad a=.28583,\quad b=.05293.
$$

Both tests use principal minors and the rational interpolation described in [the localization proof](proof.md). For the lower bound, discard a rectangle only if one of the four signed linear tangent constraints is strictly violated throughout. For the upper bound use the full square. Subdivide remaining rectangles until all Bernstein coefficients are positive.

## A positive Fourier multiplier in time

Choose angular variable $\varphi=8t+\phi$ as in [the Fourier calculation](pure.md). Use primes for differentiation with respect to $\varphi$, brackets for the mean over $2\pi$, and $k=8a,\ l=8b$. The boundary and cost data give

$$
 \rho^2=\langle(s+l d')^2+(d-k s')^2\rangle,\qquad
 .0694<S<.0795,\quad \rho<.0135 .
$$

The trigonometric polynomial $W=1+1.04\cos(2\varphi)+.50\cos(4\varphi)+.22\cos(6\varphi)+.10\cos(8\varphi)$ satisfies $0<W<3$ and $\langle W\rangle=1$. For positivity use the Bernstein test on the resulting degree-four polynomial in $\cos(2\varphi)$. Constancy of $e$ gives

$$
 e=\langle W e\rangle\ge
 \langle W(.94 k^2 s'^2+l^2 d'^2-s^2-d^2)\rangle
 \ge -.241 S^2-3\rho^2 . \tag{1}
$$

Here is the all-mode proof of the last inequality. Move both terms on the right to the left. Split into frequencies at most 20 and the high tail. With $V=(k s',l d')$, its high part satisfies $\|z_H\|_2\le u\|V_H\|_2$ for $u=1/(21l)$, using normalized RMS norms. Thus the high-high contribution is bounded below by

$$
 [3(1-u)^2-3u^2]\|V_H\|_2^2\ge2\|V_H\|_2^2 .
$$

The first term uses the reverse triangle inequality for the residual norm. Cross terms with the low modes can only reach frequency 28 because $W$ has bandwidth eight. Retain all low-low and low-high terms, using $2\|V_H\|_2^2$ only for high frequencies 21 through 28 and dropping the nonnegative higher contributions.

For clarity, write $s_{cn},s_{sn}$ for real cosine and sine amplitudes, with $s_{c0}$ the mean. Likewise for $d$. Parity of the frequency is preserved, and the two mode groups $\sigma=1$ for $(s_{cn},d_{sn})$ and $\sigma=-1$ for $(s_{sn},d_{cn})$ do not couple. Omit the zero-frequency sine. Denote the complex Fourier coefficients of $W$ by $W_n$ and let $\varepsilon=1,-1$ for a cosine and sine, respectively. For equal component with derivative scale $h=k,l$ and kinetic constant $c=.94,1$ the weighted entry for $n,j$ is

$$
 [ch^2nj(W_{n-j}-\varepsilon W_{n+j})-(W_{n-j}+\varepsilon W_{n+j})]/2 .
$$

For a positive low frequency $n$, the residual contributes diagonal $3(1+h^2n^2)/2$ and off-diagonal $3\sigma n(k+l)/2$. For the mean it contributes diagonal 3. The retained high-high entries are diagonal $h^2n^2$ only. With the angular origin chosen by the area projection, the first harmonic satisfies

$$
 S=(s_{c1}-d_{s1}/k)/2,\qquad
 0=(s_{s1}+d_{c1}/k)/2 .
$$

Add $.241$ times the first square and $50$ times the second square. The second is identically zero in this phase convention. The four resulting real symmetric matrices have sizes 28, 28, 29, 29. Exact rational elimination verifies every pivot positive, proving (1). There is no numerical Fourier truncation assumption.

## Scalar inequalities

Put $q_*=5.4$ and $C_*=2q_* k^2/(q_*+k^2)$. In the convention for the first mode used above,
$2S=|s_1-i d_1/k|$ with $s_1=s_{c1}-i s_{s1}$ and likewise for $d_1$. By weighted Cauchy–Schwarz,
$$
 \langle q_*s^2+d^2\rangle\ge(q_*|s_1|^2+|d_1|^2)/2\ge C_*S^2 .
$$

Use [the tighter shape calibration](trial_energy_rho.md) and the sharper cost ceiling $J<.026934313$ from [the repeated trial](trial.md). The loss in the half-cost is then below $.026934313/2-.013315$. The quartic lower bound, the arctangent approximation and Jensen's inequality give
$$
 \rho^2<f(S):=\frac{(.026934313/2-.013315)\cdot4/(333/106)
 - .119976\, C_*^2 S^4}{.67}.
$$
Here $.119976=.12\cdot.9998$. In particular $\rho^2<f(.0694)<.01312^2$. The upper loss $.241 S^2+3f(S)$ is increasing throughout our range since
$2(.241)>12(.119976) C_*^2(.0795)^2/.67$.
Evaluation at $.0795$ bounds that loss by $.001785$.

Finally project $z$ against $\xi=(\cos\varphi,-\sin\varphi/k)$ of norm at most one. Its pairing with the projected elliptical mode is exactly $S$. Including the means, the error satisfies

$$
 |\xi\cdot (z-(S\cos\varphi,-kS\sin\varphi))|
 \le \rho\sqrt{1.74\xi_s^2+11.8\xi_d^2}\le1.503\rho .
$$

Indeed the scalar Fourier error estimates from [pure.md](pure.md) combine in quadrature here. At frequency one the residual pair is $(i w_1/(2k),w_1/2)$, and at each higher frequency the inverse residual map has rows $(1,-inl),(ink,1)$ divided by $1-n^2kl$. In both cases the real part of the Hermitian row product vanishes. The means use independent components. Thus the squared norm of the real evaluation functional has no cross term.

Consequently $|z|\ge S-1.503\rho>.04968$, and (1) gives

$$
 \frac{|D\dot z|^2}{\kappa |z|^2}\ge
 1-\frac{.241+3(\rho/S)^2}{(1-1.503\rho/S)^2}>.32 .
$$

Use $\rho/S<.01312/.0694$ and monotonicity of the fraction. The upper metric bound gives $|\dot z|>\sqrt{1.36(.32)}(.04968)/.36>.091$.

## Verification

Run the standard-library [checker](trial_energy_check.py) after the underlying shape and localization checks. See the [exact run record](trial_energy_check.txt).

~~~sh
python -I -B trial_energy_check.py
~~~

29 December 2026 UTC. The weight was chosen to emphasize times when the short semiaxis has a large component. The proof uses the fixed rational polynomial above and all harmonics.

A revision after independent review uses the area projection in the two fundamental-frequency squares. All matrix and scalar checks were repeated with the revised projection.
