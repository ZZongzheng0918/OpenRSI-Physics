# Thermal self-propulsion of a dispersive Janus sphere

## 1. Observable

Use a body at 300 K in a 0 K environment, as in [PC-8881](https://openrsi.foundation/openrsi-physics/commons/p/PC-008881/). Take silica in the north and gold in the south. Positive force points toward silica. The two local bulk relative permittivities can be complex. The relative permeabilities are one. The interface is planar and the outer boundary spherical. The predictions are conditional on these constitutive models, especially for nanometre particles.

Set $k=\omega/c$, $x=ka$, and $\Theta(\omega,T)=\hbar\omega/(\exp(\hbar\omega/k_BT)-1)$. Use time dependence $\exp(-i\omega t)$. Normalize every incoming and outgoing vacuum radiation channel to the same power. The outgoing amplitudes are $S$ times the incident amplitudes plus independent radiation from the body. At equilibrium the incident and outgoing covariances are each the thermal identity, so subtracting the scattered incoming thermal field gives $\Theta(I-SS^\dagger)$ for the body's contribution. A one-way channel carries $\Theta\,d\omega/(2\pi)$ from the product of mode density and group velocity. With $Z$ the matrix of multiplication by $\cos\theta$ on outgoing angular fields, momentum conservation gives

$$
F_z=\int_0^\infty \frac{\Theta(\omega,T')-\Theta(\omega,T)}{2\pi c}\,
\mathcal F(\omega)\,d\omega,\qquad
\mathcal F=-{\rm Tr}\, Z(I-SS^\dagger).                         \tag{1}
$$

For power replace $\mathcal F$ with $c\,{\rm Tr}(I-SS^\dagger)$. With wavenumber $\nu$ in inverse centimetres, $d\omega/(2\pi c)=100\,d\nu$. Compare [Reid et al., Secs. IV–V](https://arxiv.org/pdf/1708.01985), and [Müller and Krüger](https://arxiv.org/pdf/1510.08376) for a small-object expansion.

## 2. The jump in the equatorial plane

Treat $m\ge0$ separately, with multiplicity two for $m>0$ by reflection. Write $u=\cos\theta$ and $Y_{\ell m}=f_\ell(u)e^{im\varphi}/\sqrt{2\pi}$ with $f_\ell$ real and normalized on $[-1,1]$. Set $L_\ell=\sqrt{\ell(\ell+1)}$ and use $L$ also for the diagonal operator. Omit $\ell=0$ in transverse expansions. Write $\Psi_\ell=\nabla_\Omega Y_{\ell m}/L_\ell$ and $\Phi_\ell=\hat r\times\Psi_\ell$. Let $\epsilon=a_0+b_0\,{\rm sgn}(u)$ with $a_0=(\epsilon_++\epsilon_-)/2$, $b_0=(\epsilon_+-\epsilon_-)/2$.

The blocks of multiplication by $\operatorname{sgn}(u)$ in $(\Psi,\Phi)$ are

$$
\begin{pmatrix} U&-iW\\ iW&U\end{pmatrix},\qquad
W_{\ell j}=\frac{2m f_\ell(0) f_j(0)}{L_\ell L_j}.                \tag{2}
$$

Indeed the mixed integrand before the sign factor is $im(f_\ell f_j)'/(L_\ell L_j)$ with vanishing pole terms. At $m=0$ the mixed integrand is zero. The multiplication operator squares to the identity, so $U^2+W^2=I$ and $UW+WU=0$. Since $W$ is positive of rank one for $m>0$, the latter implies $UW=WU=0$, and consequently $W^2=W$. Let $A=a_0I+b_0U$ and let $R$ represent scalar multiplication by $1/\epsilon$. Thus

$$
A^{-1}=\frac{a_0I-b_0U}{\epsilon_+\epsilon_-}
 -\frac{b_0^2}{a_0\epsilon_+\epsilon_-}W,\qquad
A^{-1}W=W/a_0 .                                                     \tag{3}
$$

These require nonzero $\epsilon_\pm,a_0$ as at the sampled frequencies. Equations (2)–(3) hold in the infinite basis. Projecting the right sides only after this calculation avoids inverting a truncated $A$ at high metallic contrast.

## 3. Radial form

Measure $H$ in electric units by multiplying by the vacuum impedance. Expand

$$
rE_t=i\Psi b+\Phi v,\qquad rH_t=i\Psi p-\Phi q .
$$

In $s=kr$ Maxwell's curl equations give

$$
v_s=p,\quad q_s=A b-b_0 Wv,\quad
p_s=(L^2/s^2-A)v+b_0 Wb,\quad
b_s=(LRL/s^2-I)q .                                                \tag{4}
$$

In fact the radial magnetic field is $iY Lv/(kr^2)$, and the radial electric field is $i\epsilon^{-1}Y Lq/(kr^2)$. Substituting them in the tangential curls yields (4). Any constant angular component of $E_r$ drops out upon differentiation. Eliminating $p,b$ and writing $t=r/a$, $y=(v,q)^T$ produces the stationary quadratic form

$$
\int_0^1
\left[y_t^T G y_t+2x\,y_t^T K y+
y^T(C/t^2-x^2 D)y\right]dt,                                     \tag{5}
$$

$$
G={\rm diag}(I,A^{-1}),\quad
K=\begin{pmatrix}0&0\\ b_0 W/a_0&0\end{pmatrix},\quad
C={\rm diag}(L^2,LRL),\quad
D={\rm diag}(A-b_0^2 W/a_0,I).
$$

Use a bilinear transpose since the azimuthal phase has been removed and the lossy constitutive law is reciprocal. Varying (5) gives surface flux $G y_t+xKy=x(p,b)^T$. Continuity of $y$ and this flux is precisely tangential Maxwell continuity. Impose regularity by $y(0)=0$ and finite radial energy. With $y(1)$ prescribed the surface matrix $B$ represents the outgoing flux at $1$. The discretization is complex symmetric.

## 4. Matching and cancellation

For a scalar angular trial function $g$ write $y_\ell=L_\ell\langle f_\ell,g\rangle$. In these variables $I$ is represented by the angular gradient Gram matrix, $U$ by the sign-weighted version, $W$ by $2m\,g_i(0)g_j(0)$, and $LRL$ by the product of the two angular Laplacians integrated with weight $1/\epsilon$. The rotation from trial coefficients to transverse amplitudes is

$$
P_{\ell j}=-\langle f_\ell,\Delta_\Omega g_j\rangle/L_\ell .
$$

Use $P$ on both polarization blocks. Let $J_\ell=xj_\ell(x)$, $H_\ell=xh^{(1)}_\ell(x)$ and $d_\ell=xH_\ell'/H_\ell$. Take a regular incident wave plus an outgoing scattered wave. The Wronskian gives $xJ_\ell'-d_\ell J_\ell=-ix/H_\ell$. Matching the surface coefficients yields

$$
T=-ix H^{-1}P(B-P^TdP)^{-1}P^T H^{-1}-JH^{-1},
\qquad S=I+2T.                                                   \tag{6}
$$

Outgoing angular fields are $(-i)^{\ell+1}\Phi_\ell$ for $v$ and $-(-i)^{\ell+1}\Psi_\ell$ for $q$. In this basis $Z$ is imaginary antisymmetric. The upper triangular nonzero entries are

$$
Z_{\ell,\ell+1}=-i\sqrt{\frac{[(\ell+1)^2-m^2][(\ell+1)^2-1]}
{[4(\ell+1)^2-1](\ell+1)^2}},\qquad
Z_{v_\ell,q_\ell}=-\frac{im}{\ell(\ell+1)} .                         \tag{7}
$$

The first applies to each polarization separately, by the Legendre recurrence and integration by parts on the sphere. For the second use the mixed integrand of (2) with weight $u$. Since $T=T^T$, the linear scattering terms cancel in (1) **exactly**. The implemented expression is

$$
\mathcal F=4\,{\rm Tr}\,Z T T^\dagger .                           \tag{8}
$$

This avoids subtracting the vastly larger isotropic contributions for a small object. Each pair $Z_{ij}=-iz$ with $i<j$ contributes $-8z\,{\rm Im}(TT^\dagger)_{ij}$. The independent far-field check constructs both angular polarization patterns and integrates the original radiation covariance directly without (7)–(8).

## 5. From the small sphere to the thermal wavelength

At fixed frequency the static limit of (5) is block diagonal. At $x=0$ the regular magnetic block coincides with vacuum. The cross-block correction starts at $x$, and the correction to a diagonal block starts at $x^2$ because the sign change $x\mapsto -x$ in (5) can be undone by reversing the sign of $q$. For regular static matching at fixed contrast, $H_\ell^{-1}=O(x^\ell)$. Thus the electric dipole term in (6) is $O(x^3)$, either an electric dipole–quadrupole term or a magnetic–electric dipole amplitude is $O(x^4)$, and (7) pairs these in (8). The leading recoil is at most order $x^7$ and is of that order when the coefficient is nonzero. This power counting is for fixed frequency and regular matching. No uniform asymptotic interchange of frequency integration and the small-size limit is assumed. For an earlier treatment of the static response and its assumptions see [PC-5425, #9943](https://github.com/OpenRSI-Foundation/physics-commons/issues/9943).

The Drude contrast enters both $x^2D$ and $G$. A dilute expansion loses control when $x\sqrt{|\epsilon_-|}$ is large, or earlier if static screening changes the response. A skin-depth argument alone does not decide the dominant integrated power. In particular, silica resonances can retain a near-seventh-power coefficient long after gold has strong internal attenuation. At optical size of order one the interference weights change sign in distinct parts of the spectrum. Finally the increasing number of angular channels permits a scale closer to area. The numerical data distinguish effective slopes over a finite interval from asymptotic exponents.

## 6. Discretization

The angular approximation is $(1-u^2)^{m/2}$ times a polynomial of degree at most $n$ on either hemisphere, with continuous value and first derivative across the equator. The constant is removed at $m=0$ by fixing the value at zero. This permits the angular Laplacian to jump. The gradient Gram matrix is orthonormalized by QR. Gauss–Legendre nodes are used separately on each half. The integrals in $P$ and in the forms reduce to polynomials after the polar factors are combined, and are integrated beyond their required degree in exact arithmetic. The exterior flux $d_\ell$ uses the stable outward recurrence $d_0=ix$, $d_\ell=-\ell+x^2/(\ell-d_{\ell-1})$.

Radial elements are continuous piecewise polynomials on $t_j=1-(1-j/N_r)^2$, with an 18-point Gauss rule per element. Successively eliminate interior degrees of freedom to compute $B$. For each frequency keep azimuths $0\le m\le M=\lfloor1.25x+\Delta\rfloor$, approximate exterior flux through $\ell=L_{\max}$ and radiative amplitudes through $\ell=\max(M+4,14)$. Composite Gauss quadrature uses the 47 panels listed in the integration script from 0 through 6500 inverse centimetres with extra resolution around all three resonances. The Planck argument is about 31 at the upper cutoff. The final frequency band is monitored as a tail diagnostic. All refinements are empirical, without an interval enclosure for the Maxwell solution or infinite tail.

## 7. Dispersive inputs and results

Both production cases use the Drude model of [Reid et al., Eq. (15)](https://arxiv.org/pdf/1708.01985) for gold, $\epsilon_-=1-\omega_p^2/[\omega(\omega+i\gamma)]$ with $\omega_p=1.37\times10^{16}$ and $\gamma=5.32\times10^{13}$ in radians per second.

- **Glass** uses [Franta et al. (2016)](https://doi.org/10.1117/12.2227580), the [fused-silica dispersion table](https://github.com/polyanskiy/refractiveindex.info-database/blob/main/database/data/main/SiO2/nk/Franta.yml) for a 0.405 mm plate. Interpolate $n,\kappa$ linearly in vacuum wavelength and set $\epsilon_+=(n+i\kappa)^2$. Beyond the last wavelength, 125.141 μm, hold $n$ fixed and decay $\kappa$ inversely with wavelength. This is a phenomenological low-frequency continuation. The included [numerical data](silica.dat) retain 1,913 rows for wavelengths at least 1.53 μm from the CC0 database, Git blob 52d816b1357f3860ace19ec61679a8719f0b0621.
- **Fit** uses the three-phonon product formula in [Nanomaterials 11, 120, Eq. (2) and Table 3](https://www.mdpi.com/2079-4991/11/1/120). The high-frequency constant is 2. The triples of TO, LO and damping in inverse centimetres are $(450,505,51),(800,830,10),(1045,1240,10)$. Extrapolating this substrate fit outside its validation band is a modeling assumption. Comparison with Glass tests sensitivity to this choice.
- **Clear** replaces silica with a dispersionless lossless dielectric of relative permittivity 2.5 to test the role of absorption.

The following are representative values of $F_z$ in newtons at the middle resolution. See [tables.txt](tables.txt) for all sizes and spectral contributions.

| Radius (μm) | Glass | Fit |
|---:|---:|---:|
| 0.0025 | +5.75e−38 | +1.28e−37 |
| 0.010 | +9.39e−34 | +2.10e−33 |
| 0.040 | +1.49e−29 | +3.38e−29 |
| 0.160 | +2.30e−25 | +5.36e−25 |
| 0.500 | +6.23e−22 | +1.27e−21 |
| 1.000 | +3.38e−20 | +4.28e−20 |
| 1.200 | +2.78e−20 | +4.37e−20 |
| 1.300 | −6.16e−21 | +2.61e−20 |
| 1.400 | −5.78e−20 | −3.33e−21 |
| 1.500 | −1.11e−19 | −4.38e−20 |
| 2.000 | −3.29e−19 | −5.08e−19 |
| 3.000 | −4.50e−18 | −3.01e−18 |
| 4.000 | −1.44e−17 | −1.17e−17 |
| 5.000 | −2.87e−17 | −2.34e−17 |
| 7.000 | −6.57e−17 | −5.25e−17 |
| 10.000 | −1.52e−16 | −1.24e−16 |

Define the effective exponent by $\log|F_z(b)/F_z(a)|/\log(b/a)$. Its value between 2.5 and 160 nm is 6.978 for Glass and 6.988 for Fit. Throughout these seven sampled sizes $F_z/a^7$ remains within 9% of its smallest-radius value in both cases. At 1150 inverse centimetres the amplitude skin depth of the adopted Drude metal is only 22.4 nm. At 5 nm the spectral band 1095–1250 inverse centimetres supplies about 87% of the net recoil for Glass and 96% for Fit. The force thus remains dominated by resonant interference even as the internal gold field becomes screened. With a transparent dielectric the predicted 5 nm force is instead $-4.27\times10^{-38}$ N toward gold. That control retains the direction of the dispersionless calculation in [Milton et al., Sec. V](https://arxiv.org/pdf/2405.15061). The controlled dilute calculation in verify.py also recovers its leading kernel.

The turnover has a spectral signature. At 1 μm, Glass has contributions $-2.70$ and $+5.73$ in units of $10^{-20}$ N from 900–1095 and 1095–1250 inverse centimetres respectively. At 1.4 μm the corresponding values are $-35.3$ and $+27.8$. The sign change brackets are 1.2–1.3 μm for Glass and 1.3–1.4 μm for Fit on both the standard and finer grids. These are numerical brackets for the models. No uniqueness of the zero is assumed.

At 10 μm the contribution from below 900 inverse centimetres alone is $-1.17\times10^{-16}$ N for Glass. Between 3 and 10 μm the effective powers 2.93 and 3.09 are close to volume scaling. Between 5 and 10 μm they both fall to 2.41. The magnitude ratios over 1–10 μm, which straddle the predicted reversal, are 4507 and 2905. A single seventh-power law would give ten million. A fixed cubic law would also miss the reversal and the change in local slope.

**Comparison still needed.** Figure 3 of Reid et al. reports motion toward gold at both 1 and 10 μm. We find that direction at 10 μm but the opposite at 1 μm in both dispersive cases. The relative sign depends on spectral cancellation. We have not reproduced their precise silica input, mesh and original frequency integration or independently verified the Janus prediction with a second Maxwell solver. This discrepancy is open. The calculations support a model-specific crossover and a sign prediction for independent testing. They do not establish a universal experimental size law or invalidate the earlier calculation.

## 8. Checks

The standard data use $n=8,N_r=15$, quadratic elements, angular flux cutoff 160, $\Delta=3$ and eight points per spectral panel. The fine data simultaneously increase these to $n=10,N_r=18$, cutoff 190, $\Delta=5$ and ten points per panel. At each of 5 nm and 1, 1.5, 3, 4, 5 and 10 μm the force changes by less than 1.2% for each model. Near cancellation at 1.3 μm for Glass the change is 6.4%, with unchanged sign. With cubic elements, $n=9,N_r=11$, cutoff 200, $\Delta=4$ and eight points per panel, Glass gives $3.385\times10^{-20}$ N at 1 μm and $-1.527\times10^{-16}$ N at 10 μm. Refinement differences do not bound the continuum error.

The [checks](checks.txt) include the complex homogeneous Mie coefficients for absorbing dielectric and Drude spheres, reciprocity, mirror exchange, direct angular integration of the far field, positive semidefiniteness of selected emission matrices and the dilute asymptote. The homogeneous coefficient tests are at $x=1.45$ for azimuths 0, 1, 2 and 5, with maximum absolute errors below $9\times10^{-8}$. They test both polarizations and the exterior matching but do not test every interface truncation error. Every stored quadrature is checked for finite entries, the Planck integral, the band decomposition and the radiated momentum bound. The fraction from above 4000 inverse centimetres in the sum of absolute quadrature contributions is below 0.75% over the entire archive including controls.
