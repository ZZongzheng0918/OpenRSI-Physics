# A two-face elastic response for grain-boundary rearrangements and a rate test

**Physics Commons [PC-6841](https://openrsi.foundation/openrsi-physics/commons/p/PC-006841/)** · Research draft for review

## 1. What is determined

Take an infinite planar sandwich. Two grains occupy half-spaces and the finite layer has faces $z=\pm H/2$. Each solid has a constant stiffness $C_{ijkl}$ with both minor symmetries and major symmetry, strictly positive on symmetric strains. Rotate each grain tensor by its given orientation on all four indices. Each zone is a transformation strain with the same stiffness as the surrounding layer. Changes of modulus inside a zone require another calculation.

The position and orientation dependence of a single barrier and the interaction of two zones follow from (1)–(9). There is only a six-dimensional boundary solve for each planar wavevector. Equation (11) gives the steady rate for an explicitly specified renewal law. We compare to a published fit to an aluminium bicrystal simulation. For the specified populations, strains and attempt rate, *even the largest allowed elastic barrier* gives a rate far above that fit. This falsifies this elastic-barrier closure for that comparison. It does not imply that all possible mechanisms or parameter sets fail.

The rate comparison uses the atomistic fit at its reported temperature. Other temperatures below are predictions under frozen material inputs. Our goal is to make the layer calculation independent of fitting any rates.

## 2. Mechanical problem

Write $e(u)=(\nabla u+\nabla u^\top)/2$. Let $\chi_i$ indicate the oblate spheroid with center $r_i$, semiaxes $(R,R,R/2)$ and rotation $O_i$, contained in the open layer. Allow different volumes and rotations in the general formulas. Use prescribed symmetric strain $E_i$ in each. For shear with a transient expansion a useful convention is

$$
 E_i=\gamma_i(s_i n_i^\top+n_i s_i^\top)/2 +\eta_i I/3,
 \qquad |s_i|=|n_i|=1,\quad s_i\perp n_i .
$$

Here $\gamma$ is engineering shear and $\eta$ is volume strain. The eigenstress is $\tau_i=C_0:E_i$, with layer tensor $C_0$. Define $F=\sum_i E_i\chi_i$ and the minimum over the homogeneous finite-energy displacement space $\dot H^1(\mathbb R^3;\mathbb R^3)$

$$
 \mathcal E(F)=\min_u\frac12\int (e(u)-F):C(x):(e(u)-F)\,dx. \tag{1}
$$

Compactly supported smooth functions suffice by completion. The Fourier identity $|\mathrm{sym}(v\otimes k)|^2\ge |v|^2|k|^2/2$ gives coercivity. The Euler equation is a coercive variational equation with continuous right hand side, so the minimizer exists, is unique in this space, and depends linearly on $F$. Its common trace and the weak equation enforce continuous displacement and normal traction, including across the bonded faces. At a zone boundary use **total** stress $C:e(u)-C_0:F$. There are no competing surface loads.

Write $\mathcal E=\frac12\sum_{i,j}K_{ij}$. The elementary self-energy is $K_{ii}/2$ and the excess energy of two simultaneous events over two separate ones is $K_{12}=K_{21}$. Explicitly, with $u_j$ solving (1) for source $j$ alone,

$$
 K_{ij}=\int \chi_i\chi_j E_i:C_0:E_j-\int\chi_i\tau_i:e(u_j).
$$

This follows by testing one weak equation against the other solution. It also gives reciprocity, nonnegativity of the full matrix and $|K_{12}|^2\le K_{11}K_{22}$. A zero test displacement gives the upper bound used in Section 7.

## 3. Infinite reference solid

Use $\widehat f(k)=\int e^{-ik\cdot x}f(x)\,dx$ with inverse measure $dk/(2\pi)^d$. First fill all space with $C_0$. For $a,b\in\mathbb R^3$ let $A(a,b)_{ik}=(C_0)_{ijkl}a_j b_l$. Summation in this definition is over $j,l$. Define

$$
 P_{ij}(u)=E_i:C_0:E_j-(\tau_i u)^\top A(u,u)^{-1}(\tau_j u).
$$

Eliminating the three displacement components in the Fourier quadratic gives the reference contribution

$$
 K^0_{ij}=\int \overline{\widehat\chi_i(k)}\,\widehat\chi_j(k)P_{ij}(k)\frac{dk}{(2\pi)^3}.
 \tag{2}
$$

Indeed the strain at $k$ lies in the range of $v\mapsto i\,\mathrm{sym}(v\otimes k)$, whose stiffness Gram matrix is $A(k,k)$. Thus $P$ is a positive semidefinite residual Gram matrix, homogeneous of degree zero and bounded above by the unrelaxed Gram matrix. Values at zero are immaterial. The integrals are absolutely convergent by Plancherel and Cauchy–Schwarz.

Set $D_i=O_i\,\mathrm{diag}(R_i,R_i,R_i/2)$, $V_i=4\pi|\det D_i|/3$. Ball integration gives

$$
 \widehat\chi_i(k)= V_i e^{-ik\cdot r_i}\,f(|D_i^\top k|),
 \qquad f(w)=3(\sin w-w\cos w)/w^3,\qquad f(0)=1.
$$

For a common shape matrix $D$ one radial integral disappears exactly. With $b=D^{-1}(r_i-r_j)$ and $V=V_i$,

$$
 K^0_{ij}=V\int_{S^2}P_{ij}(D^{-T}\omega)
 \,w(|b\cdot\omega|)\frac{d\omega}{4\pi},\qquad
 w(t)=(1-3t/2+t^3/4)\mathbf1_{[0,2]}(t).
 \tag{3}
$$

To see this, put $k=D^{-T}r\omega$ and pair antipodal directions. The cosine transform of $r^2 f(r)^2$, normalized to one at zero, is the normalized autocorrelation of the derivative of the ball slice $\pi(1-z^2)_+$. On the overlap interval this is $\int_{-1}^{1-t}z(z+t)\,dz/(2/3)$, giving the signed weight above. Plancherel at coincidence fixes $V$. For efficient quadrature take the polar axis along $b$ and integrate only $0\le\cos\theta\le\min(1,2/|b|)$, using evenness.

### Exact bulk check

Let $C_0$ be isotropic with shear modulus $G$ and Poisson ratio $1/3$, hence Lamé parameter $2G$. Set $D=R\,\mathrm{diag}(1,1,1/2)$. In (2) the inverse acoustic tensor for a unit direction $v$ is $(I-3vv^\top/4)/G$. For unit shear in $xz$, $P/G=1-v_x^2-v_z^2+3v_x^2v_z^2$. With $u=|\omega_z|$ one has $v_z^2=4u^2/(1+3u^2)$. The azimuthal average and integral give

$$
 \beta_1=\int_0^1\frac{(1-u^2)(1+15u^2)}{2(1+3u^2)^2}du
 =-\frac76+\frac{8\pi}{9\sqrt3}=0.445599434\ldots .
$$

For $I/3$ the eigenstress is $8GI/3$ and the residual is $G(8/3-16/9)=8G/9$. The mixed term vanishes by reflection in the isotropic aligned case. Thus the energy is $VG(\beta_1\gamma^2+8\eta^2/9)/2$, reproducing both coefficients in [Linda and Padmanabhan, Table 1 and Eq. (16)](https://arxiv.org/pdf/2606.29061v2). The numerical method retains mixed terms.

## 4. Replacing both exterior solids

Fix planar wavevector $\xi=k m$, $k>0$, $|m|=1$, $m\perp n=e_z$. Use a planar transform and write $u$ for the transformed displacement, $w$ for transformed physical traction on the plane with normal $n$. Put $T=A(n,n), S=A(n,m), Q=A(m,m)$ in each solid, using that solid's tensor. For one source write $\phi_i(\xi,z)$ for the planar transform of its indicator. The ordinary differential system inside the reference material is

$$
 \frac{d}{dz}\binom{u}{w/k}
 =k M\binom{u}{w/k}+c_i\phi_i,\quad
 M=\begin{pmatrix}
 -iT^{-1}S&T^{-1}\\ Q-S^\top T^{-1}S&-i S^\top T^{-1}
 \end{pmatrix},\quad
 c_i=\binom{T^{-1}\tau_i n}{i(\tau_i m-S^\top T^{-1}\tau_i n)} .
 \tag{4}
$$

Here the italic $i$ multiplying a matrix denotes the imaginary unit. Indeed $w=Tu'+ikSu-\tau_i n\phi_i$ and equilibrium gives $w'=k^2 Q u-ikS^\top u'+ik\tau_i m\phi_i$. Equations hold distributionally and absorb all eigenstress jumps.

Let the decaying subspaces at positive and negative infinity be the column spaces of $[I;Z_+]$ and $[I;Z_-]$, respectively, using vertical stacking. The displacement generators are $B_\pm=T^{-1}(Z_\pm-iS)$. These subspaces always exist. An imaginary eigenvalue $ia$ would give the singular real acoustic tensor $A(m+an,m+an)$ on substituting the associated plane wave, impossible by positivity. Continuation to isotropic stiffness through positive tensors gives three modes on each side, counted algebraically, including generalized vectors. A decaying solution with zero face displacement has zero strain by integration by parts on its half-line, so vanishes since $k>0$. This proves the graph property. The same integration with two decaying solutions identifies $-Z_+$ and $Z_-$ as Hermitian positive definite energy forms after division by $k$. No simplicity of roots is needed.

Use $Z_\pm,B_\pm$ from the reference film unless a grain is indicated. Split $c_i=[I;Z_+]c_{i+}+[I;Z_-]c_{i-}$. With $U=(Z_- -Z_+)^{-1}$ this gives $c_{i+}=U(Z_-c_{i,1}-c_{i,2})$, $c_{i-}=c_{i,1}-c_{i+}$, using the upper and lower three entries of $c_i$. The two traces of the *unbounded reference solution*, ordered bottom then top, follow by propagation from each source sheet,

$$
 F_i=\binom{-\int e^{kB_-(-H/2-z)}c_{i-}\phi_i(\xi,z)\,dz}
 {\phantom{-}\int e^{kB_+(H/2-z)}c_{i+}\phi_i(\xi,z)\,dz}.
 \tag{5}
$$

The minus sign ensures that crossing the source sheet upward gives exactly the jump in (4).

For this same infinite solid apply two planar sheet forces. A single force $f$ makes $w_{\rm below}-w_{\rm above}=f$, so the local displacement is $Uf/k$. Propagating to the opposite face gives the two-face compliance $G_0/k$,

$$
 G_0=\begin{pmatrix}U & e^{-kHB_-}U\\ e^{kHB_+}U&U\end{pmatrix},
 \qquad
 D_*=\mathrm{diag}(Z_{\rm lower,-}-Z_-, Z_+-Z_{\rm upper,+}).
 \tag{6}
$$

The map from force to displacement is Hermitian positive definite by the energy identity, since distinct nonzero face loads cannot produce zero strain. The exterior replacement changes only the two half-space energies at fixed boundary values. For summed reference trace $F_*=\sum_i F_i$, the excess quadratic to minimize over the actual pair of face traces $a$ is

$$
 \frac k2(a-F_*)^*G_0^{-1}(a-F_*)+\frac k2 a^*D_*a.
 \tag{7}
$$

In fact the constrained reference correction is the solution for sheet forces enforcing the trace increment. Its cross term with the unconstrained minimizer vanishes by stationarity. The new quadratic has positive definite Hessian by elastic positivity on the joined domain. Hence $a=(I+G_0D_*)^{-1}F_*$ and the desired response is

$$
 K_{ij}=K^0_{ij}+
 \int_{\mathbb R^2}\operatorname{Re}
 \left[k F_i^*D_*(I+G_0D_*)^{-1}F_j\right]\frac{d^2\xi}{(2\pi)^2}.
 \tag{8}
$$

The matrix between traces is Hermitian since $D_*(I+G_0D_*)^{-1}=(I+D_*G_0)^{-1}D_*$. The correction vanishes for both grains equal to the film. A softer exterior is allowed, including singular $D_*$. For fixed material tensors the replaced and original constrained homogeneous energies are comparable with positive constants, by comparing the integrands before minimizing. Thus $G_0^{1/2}D_*G_0^{1/2}$ has eigenvalues in a compact subinterval of $(-1,\infty)$. Alternatively this follows by subtracting the identity in the comparison of the two Hessians. The correction is bounded by a constant times the reference trace energy. The latter is bounded by the strain energy of the reference minimizer without subtracting the eigenstrain, which is finite by (1). This also controls cross terms by polarization and justifies the integration. The zero-frequency plane is a null set.

### Closed expression for the implemented layer

In units $R=1$ let the layer be isotropic, with aligned zones centered at $(a_i,z_i)$, $a_i\in\mathbb R^2$. For $s=+1$ or $-1$, set $N_s=B_s+sI$, $d_s=H/2-s z_i$, $b=\sqrt{3}/2$. The isotropic acoustic roots are $\pm1$ with Jordan blocks at most two, so $N_s^2=0$. One way to see this is to rotate $m$ to the first axis. The perpendicular in-plane polarization then has a simple root at each sign and the remaining two-dimensional plane has characteristic determinant $G(\lambda+2G)(t^2-1)^2$ for exponential $e^{ktz}$.

The face at sign $s$ has the expression

$$
 F_{i,s}=sV e^{-i\xi\cdot a_i-kd_s}
 \left[f(kb)I+s k\left(d_s f(kb)+\frac{f'(kb)}{4 b}\right)N_s\right]c_{is}.
 \tag{9}
$$

Indeed integrate $e^{-i\xi\cdot x+s k(z-z_i)}$ on the centered spheroid using the entire series for the ball transform in the squared wavenumber. Differentiating with respect to the real exponential coefficient gives the first axial moment and the displayed derivative. For a general anisotropic film one can integrate (5) directly, as in the supplied general-mode check. The planar transform for an aligned zone at offset $t=z-z_i$ is $e^{-i\xi\cdot a_i}2\pi r(t)J_1(kr(t))/k$, where $r(t)=\sqrt{1-4t^2}$ for $|t|\le 1/2$, and zero outside. For tilted axes (5) still applies by taking the planar transform of each elliptical slice.

## 5. A specified Al bicrystal

We use the tilt geometry in [Gouissem, Sarangi, Deng and Sharma, *Computational Materials Science* 104, 200–204 (2015), Fig. 1 and Eqs. (2)–(4)](https://sharma.me.uh.edu/wp-content/uploads/2015/09/afif-grainboundary-sliding.pdf) ([DOI](https://doi.org/10.1016/j.commatsci.2015.03.033)). Their simulation is a finite specimen with periodic in-plane directions, free exterior space, atomistic energy landscapes, barriers and kinetic Monte Carlo. We compare its published constitutive fit to an idealized continuum model. We retain the common tilt axis, applied shear along that axis, misorientation, temperature for comparison and nominal attempt frequency. We do not identify a local continuum site with a particular atomistic trajectory.

* The $x,y,z$ axes here correspond to the paper's $y,z,x$ axes. The rows of the two orientation matrices are normalized versions of $(0,0,1),(1,-1,0),(1,1,0)$ and $(-1,-1,3),(1,-1,0),(3,3,2)$. Both are right handed. The tilt has cosine $3/\sqrt{11}$, about $25.24^\circ$ in angle. Either common shear sign is equivalent.
* Use the cubic triplet $(106.75,60.41,28.34)$ GPa for $(C_{11},C_{12},C_{44})$ from [NIST-hosted Table 7.1, Al row](https://tsapps.nist.gov/publication/get_pdf.cfm?pub_id=851172#page=3). These are fixed reference constants, not specifically measured 750 K stiffnesses. The film has $G=15$ GPa, $\nu=1/3$, $H=1.6R$. These are prescribed model inputs. We vary the exteriors analytically in Section 7.
* Adopt the grain-boundary example $\gamma=0.10$, $\eta=0.05$, $R=2.5b$ of [Linda and Padmanabhan, p. 8](https://arxiv.org/pdf/2606.29061v2#page=8), with nominal Al length $b=0.286$ nm. Thus $R=0.715$ nm. Use $n_i=e_z$ and $s_i=e_y$ or $e_x$.

A stiffness in GPa times $R^3$ with $R$ expressed in nm is converted to joules by multiplying by $10^{-18}$. For modes $S_x,S_y,I/3$ with $S_j=(e_j n^\top+n e_j^\top)/2$, the central $K$ block in $\mathrm{GPa}\,R^3$ is approximately

$$
 \begin{pmatrix}
 15.1988835 &0&0.0041995\\
 0&15.1590580&0\\
 0.0041995&0&29.4518899
 \end{pmatrix}.
 \tag{10}
$$

The vanishing mixed $y$ entries also follow from reflection $y\mapsto-y$ in both cubic grains. A mixed $x$ entry survives. The following pair energies use a central $y$ event and a second event at the listed relative position. Both include expansion.

| Second center in units of $R$ | Self, $y$ (eV) | Pair, $yy$ (meV) | Pair, $yx$ (meV) |
|---|---:|---:|---:|
| $(3,0,0)$ | 0.256913 | −3.768 | −0.203 |
| $(0,3,0)$ | 0.256913 | −8.912 | −0.255 |
| $(2.4,1.8,0.1)$ | 0.257441 | −5.004 | −1.991 |

At depths $z/R=+0.2,-0.2$ self-energies for $y$ are approximately $0.259132$ and $0.259046$ eV, respectively. These are separate test positions. The computation does not simultaneously populate overlapping zones.

## 6. A deliberate kinetic closure

Elasticity provides an energy function on specified configurations. To obtain a rate one must additionally say what the activated and relaxed configurations are, how much slip they transport, and what happens to a site after a hop. Here is one completely specified choice.

In a square array of spacing $3R$, total site density $\rho=1/(3R)^2$, give half the sites the $y$ orientation and half $x$. For example, alternate rows of constant $y$. Apply a uniform far-field shear traction of magnitude $\sigma$ along $y$ on planes normal to $z$. A background solution with tractions $(0,\sigma,0)$ and zero tangential strains exists in each material by solving the invertible normal block for the displacement gradient in $z$. Integrate these gradients continuously across the faces. In the isotropic film the stress is then pure $yz$ shear. The interaction with a prescribed strain under fixed tractions is minus the background stress contracted with the strain and integrated over the zone. This follows by expanding the loaded potential around the background, where first variations in displacement cancel. The resulting midpoint work per $y$ zone is $\sigma h$, $h=V\gamma$. An $x$ site has zero bias and zero transported $y$ slip.

Compare two independent renewal models. In one, active sites transform singly ($g=1$). In the other, disjoint neighboring sites of the same row transform together ($g=2$), separated by $3R e_x$. The density of active groups is $\rho/(2g)$. There is no interaction between successively relaxed groups. The zero-load midpoint energies are $B_1=K_{11}/2$ and $B_2=2B_1+K_{12}$ for that pair. At the midpoint use the specified shear and transient dilation. A completed hop connects equivalent relaxed minima with plastic moment $2gh$ along the driven direction and no permanent dilation. This symmetric midpoint prescription is an explicit modeling assumption. Reversing a hop gives the same zero-load barrier by $y$ reflection. The changes of slip per unit area follow by integrating the engineering plastic shear over the volume and dividing by the interface area.

The two Poisson intensities per group are $\nu_0\exp[-(B_g\mp g\sigma h)/(k_B T)]$, giving the work ratio $\exp[2g\sigma h/(k_B T)]$. Use $\nu_0=10^{13}\,\mathrm{s}^{-1}$, the order specified independently in the atomistic paper near Eq. (3). Multiplying the difference of intensities by group density and completed slip moment gives the stationary mean velocity

$$
 v_g(\sigma,T)=2\rho h\nu_0 e^{-B_g/(k_BT)}
                       \sinh(g\sigma h/(k_BT)).
 \tag{11}
$$

The law of large numbers for Poisson counts gives the same long-time velocity for a repeating population. Finite mixtures with prescribed site fractions give the corresponding convex combinations. Other choices of slip moment, background strains, barrier entropy, elastic memory or distributions of active sites change the model. Even at fixed elastic energies, densities and attempt frequencies, adding a nonelastic saddle cost $Q$ multiplies both rates by $e^{-Q/(k_BT)}$ while preserving detailed balance. Thus elasticity alone cannot identify the physical sliding rate.

### Numerical comparison

The reference curve at 750 K is the published fit, with stress $t$ in MPa, $v_{\rm ref}=27\sinh(40t/2000)$ Å/s. We evaluate that function, without claiming that every evaluation point was sampled or that the fit extrapolates to all small stresses. Our prefactor, stress bias and activation energies are specified independently of it. Here $B_1\simeq 0.256913$ eV, $B_2\simeq 0.510057$ eV, $V\simeq 0.765556$ nm³ and $h\simeq 0.076556$ nm³.

| $T$ (K) | $t$ (MPa) | $v_1$ (Å/s) | $v_2$ (Å/s) | Fit (Å/s) |
|---:|---:|---:|---:|---:|
| 600 | 130 | $3.50\,10^{10}$ | $9.48\,10^8$ | — |
| 750 | 50 | $2.36\,10^{10}$ | $1.01\,10^9$ | 31.73 |
| 750 | 130 | $6.97\,10^{10}$ | $4.16\,10^9$ | 180.76 |
| 750 | 170 | $1.01\,10^{11}$ | $7.63\,10^9$ | 404.06 |
| 750 | 200 | $1.30\,10^{11}$ | $1.19\,10^{10}$ | 736.83 |
| 900 | 130 | $1.08\,10^{11}$ | $1.51\,10^{10}$ | — |

At 130 MPa, 750 K the one-zone law overshoots by a factor of about $3.86\times10^8$. A single additive barrier matching this one point would require $k_BT\log(v_1/v_{\rm ref})\simeq1.28$ eV. It could not correct the stress dependence. No such correction is used in the table.

## 7. An analytic exclusion independent of quadrature

**Bound for this closure.** Keep the film and kinetic inputs above. For any positive exterior stiffnesses, the mathematical rates (11) exceed the reference fit throughout $0<t\le200$ MPa at 750 K by factors greater than $10^5$ for singles and $100$ for pairs. Positive stress-reduced forward barriers are guaranteed for the two specified crystals and all rotations of their elastic tensors. In defining the symmetric law for more general grains one prescribes a common midpoint barrier for both directions. The same upper bound applies to an average of two reflected trial barriers.

First, since the two zones are disjoint, the zero displacement trial in (1) gives

$$
 B_g\le g B_{\rm cap},\qquad
 B_{\rm cap}=\frac V2\left[G\gamma^2+(8G/3)\eta^2\right]
           \simeq 0.597278\ {\rm eV}.
$$

This holds for every interface depth and orientation that keeps these zones in the film. In SI units $k_B=1.380649\times10^{-23}$ J/K. Write $s=10^6 h/(750 k_B)$. Then $0.00739<s<0.00740$ in inverse MPa, hence $g s<0.02$. For $0<a<b$, $\sinh(at)/\sinh(bt)$ decreases strictly on the positive axis since $x\coth x$ increases (use $\sinh(2x)>2x$). A lower bound for each ratio is therefore obtained at the cap and at $t=200$. Even the loose inequalities

$$
 10^{10} 2\rho h\nu_0>3.3\,10^{12},\quad
 B_{\rm cap}/(750 k_B)<9.3,\quad 200s>1.47,\quad 27\sinh(4)<750
$$

give ratios above the stated factors by bounding them below by $3.3\,10^{12} e^{-9.3g}\sinh(1.47g)/750$. In the second expression $B_{\rm cap}$ is in joules. The file [verify.py](verify.py) checks these inequalities by rational arithmetic. It uses the alternating series in Machin's identity and bounds the tail of the exponential past degree 40 by a geometric progression.

Second, to check positivity, the cubic stiffness dominates the film as a quadratic form at any orientation. The eigenvalues on volumetric, diagonal deviatoric and off-diagonal strains in crystal axes are $C_{11}+2C_{12},C_{11}-C_{12},2C_{44}$, exceeding the film's $120,30,30$ GPa respectively. Thus (1) is at least the homogeneous-film energy. For one zone the homogeneous lower bound is larger than $0.049 V$ in units of GPa times volume, whereas the largest work is $0.020 V$ in the same units.

For the pair, $0\le P_{11}\le 0.25$ GPa with the strain amplitudes used here, and $P_{12}=P_{11}$ for equal strains. At separation $3R e_x$, $|b|=3$ in (3). Integrating the absolute weight, with the sign change at $\sqrt 3-1$, gives $\int_0^2 |w(t)|dt/3=\sqrt3-3/2<0.233$. The pair's homogeneous energy divided by $V$, in GPa, is therefore at least

$$
 15(0.445\,\gamma^2+(8/9)\eta^2)-0.25(0.233)>0.040.
$$

This exceeds even the maximum work per $V$ on the pair at 200 MPa. The inequalities therefore test a regime of positive barriers.

Finally the fit's shape cannot be recovered even by freely rescaling the positive prefactors of singles and pairs. For any nonzero sum $u(t)=\sum_g A_g\sinh(g s t)$, $A_g\ge0$, the ratio $u'''(0)/u'(0)$ is a convex average of $(g s)^2$. The maximum $(2s)^2$ is strictly below $0.02^2$. Analyticity therefore rules out equality on any open stress interval with that fit. This tests exact agreement with a phenomenological curve. It does not assign an uncertainty to the underlying atomistic simulations.

### Allowing any radius and a distribution of group sizes

The shape and amplitude give a stronger joint test. Retain the film moduli, strains, $\nu_0$, half active fraction and rule $\rho(R)=1/(3R)^2$. Consider *any finite mixture by area* of populations of the form (11). The weights sum to one. Each may choose its own radius, layer thickness, exterior tensors, depth, and geometry of disjoint simultaneous zones. All members of an active group shear along the load, have equal radius within that group, and use the same midpoint convention as above. Allow each group size to be any integer from 1 to 13. Then even these freedoms cannot reproduce the fit exactly at 750 K on any open stress interval.

Indeed each nonzero contribution has the form $A_j\sinh(a_j t)$, where $a_j=10^6 g_j h_j/(750 k_B)>0$ and $A_j>0$ includes the area fraction. For their sum $u$,

$
 \frac{u'u^{(5)}-(u''')^2}{(u')^2}
 =\operatorname{Var}_{p(t)}(a_j^2),
 \quad p_j(t)=\frac{A_j a_j\cosh(a_j t)}{u'(t)}.
 \tag{12}
$

For the fit this expression vanishes, so every slope must be identical, and $u'''/u'=0.02^2$ fixes each at $0.02$. The common group activation volume is therefore $g h=0.20709735$ nm³. Thus the allowed radius in nm is $R_g=[3(0.20709735)/(2\pi\gamma g)]^{1/3}$. The unrelaxed energy cap now gives

$
 \frac{g B_{\rm cap}}{750k_B} =
 \frac{0.125\times10^9}{0.10}\frac{0.02}{10^6}=25.
$

Before area weighting each amplitude in Å/s is consequently at least

$
 \frac{2\cdot10^{14}\cdot0.20709735}{9g R_g^2}\exp(-25).
 \tag{13}
$

This decreases as $g^{-1/3}$. Even at $g=13$ the value is greater than 27, verified by cubing and rational enclosure in [verify.py](verify.py). Their convex average cannot equal 27. Thirteen is the last integer certified by this particular bound. This argument supplies no matching solution for larger groups. Inactive patches, a smaller active density, kinetic bottlenecks, or a different relation between work and zone volume are outside this test. The exclusion concerns the published analytic fit, without treating its parameters as exact properties of the actual metal.

## 8. Scope and numerical checks

The supplied [code](verify.py) uses NumPy and SciPy. The analytic formulas cover arbitrary strictly positive stiffnesses and orientations. The fast integrated example specializes to the isotropic layer (9) with anisotropic grains. The separate routine for general layers uses (5) with an aligned shape, direct matrix exponentials and axial quadrature. It is exercised at four wavenumbers with an anisotropic test film. For the reference computation:

* The direct forced six-component system (4), integrated from the bottom with free face displacement and matched to the upper decaying graph, agrees with the trace update at three nonzero frequencies to relative error below $10^{-12}$ in the recorded run.
* The angular integral (3) uses Gauss–Legendre in polar cosine and periodic azimuth summation. Self and interaction terms are recomputed with more nodes. For (8) the radial Gauss order, dimensionless cutoff and azimuth count change together from $(112,30,80)$ to $(176,42,160)$. The largest absolute entry change was below $2\times10^{-12}$ in $\mathrm{GPa}\,R^3$ for the displayed configuration set.
* Stable subspace residuals, impedance signs, reciprocity, positive exterior corrections for stiffer grains and zero correction in matched materials are checked. The six centers used for test matrices include alternatives at different depths. Only the disjoint pairs specified above are used for kinetic predictions.

Refinement differences gauge numerical stability. They do not certify quadrature error bounds. The analytic exclusions in Section 7 require no numerical interface computation. All rate conclusions depend on the stated choices for the film, shear path, renewal assumption, site densities and attempt law. The comparison diagnoses a discrepancy and cannot distinguish additional saddle energy from rarer active sites, kinetic constraints, or limitations of continuum elasticity at the chosen size. It gives no universal experimental sliding law.
