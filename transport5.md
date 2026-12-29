# A stationary rearrangement inequality for the irrational case

This is an auxiliary lemma for [the erasure problem](SOLUTION.md). Let $[u,d]$ have determinant $-1/x$, $x>0$. Write $\mathbb T^2=\mathbb R^2/\mathbb Z^2$. Suppose $k\cdot u\ne0$ for all nonzero integer vectors $k$. Let $Z$ be standard normal, and conditionally on $Z=z$ suppose $V,V'$ each have density $g_\sigma$. Suppose $T$ has finite second moment and
$$
 dV+uT+\theta=dV'\quad\text{on }\mathbb T^2,\qquad
                  \mathbb E(T\mid Z)=BZ .                         \tag{1}
$$

For uniform $\xi$ on the torus set
$$
 \mu_\xi=\sum_{\xi+ut=dv\bmod1}xg_\sigma(v)\,\delta_t,\qquad
 \nu_\xi=\mu_{\xi+\theta}.                                         \tag{2}
$$
Sum over all real solutions $(t,v)$, including coinciding locations. The intensity of either measure is one by unfolding the integer translates and using the Jacobian $1/x$. These are stationary with respect to $\xi\mapsto\xi+uh$, which shifts the time points by $-h$.

For a locally finite measure $\mu$ here let $R_\mu(t)$ be the signed mass from 0 to $t$, with right-continuous convention, and $Q_\mu$ its generalized inverse. For $\mu_\xi$ write $Q_0=Q_{\mu_\xi}$ and for $\nu_\xi$ write $Q_1=Q_{\nu_\xi}$. Define
$$
 C_*(a)=\mathbb E_\xi\int_{\{r:Q_0(r)\in[0,1)\}}
                      |Q_0(r+a)-Q_0(r)|^2\,dr .                    \tag{3}
$$
Then
$$
                      \mathbb E T^2\ge\mathbb E_Z C_*(BZ).         \tag{4}
$$

## 1. Stationary plans and flux

The points in the $(t,v)$ plane in (2) form a lattice translate. On compact sets of nonsingular matrices and positive Gaussian variances, each unit square has a uniformly bounded point count, by uniform separation. Summing the Gaussian tails in vertical strips gives a uniform bound on mass per unit time. Every time interval of some fixed length carries a uniformly positive mass, since a bounded fundamental parallelogram ensures a point within fixed distance of its midpoint at mark zero. In particular $Q_i$ exist on the whole line, and every quantile displacement within a single measure is bounded by $C(1+|a|)$ for mass offset $a$. All functions may be defined measurably by countable sums and inverses. The probability of an atom at any prescribed cut is zero by the intensity formula.

Fix a conditional coupling in (1) at almost every $z$. For each mark $v$ its allowed offsets $(t_0,w)=(T,V'-V)$ solve $ut_0-dw=-\theta\bmod1$, a fixed countable set. Disintegrate into measurable probabilities $p_{t_0,w}(v)$. Send the mass of every point $(t,v)$ in (2) to $(t+t_0,v+w)$ with those fractions. The target is $\nu_\xi$ almost surely. Indeed $\sum_{t_0,w}g_\sigma(v'-w)p_{t_0,w}(v'-w)=g_\sigma(v')$ almost everywhere by the target marginal in (1), and the null exceptional marks have zero intensity. This gives a stationary plan on the line. Unfolding as for (2), its expected displacement squared per unit length is $\mathbb E(T^2\mid Z=z)$ and its mean signed displacement per unit length is $Bz$.

Let $K_\xi(t)$ denote the net mass of this plan crossing a cut $t$ to the right, subtracting left-going mass. Its absolute crossing mass is finite almost surely at each fixed cut by stationarity and the first absolute displacement moment. Its mean at zero is $Bz$. To justify these identities, unfold at the source position and integrate the indicator that the cut lies in the swept interval. A displacement of length $d_0$ contributes an interval of length $|d_0|$. The flux increments satisfy
$$
 K_\xi(t)=K_\xi(0)+R_{\mu_\xi}(t)-R_{\nu_\xi}(t)
$$
off atoms. In particular any two stationary plans with these same marginals have flux difference invariant under translation of $\xi$ by $uh$ for every fixed $h$ almost everywhere. An integrable function invariant in this sense is constant almost everywhere, since its Fourier coefficients at nonzero $k$ are multiplied by $e^{2\pi i h k\cdot u}$ for all $h$. Choose one good $z_0$ and put $K^0_\xi=K_\xi(0;z_0)-Bz_0$. Then for almost every $z$ the flux at zero equals $K^0_\xi+Bz$ almost surely. This step uses irrationality. It requires no regularity in $z$ beyond disintegration.

## 2. Sorting at a prescribed flux

At each such $z$ match in increasing order
$$
       Q_0(r)\ \longmapsto\ Q_1(r+K^0_\xi+Bz),\qquad dr .
$$
The mass shift gives exactly the specified signed flux through every continuity cut by subtracting the two cumulative masses. This plan is stationary by the flux increment rule. Translating the time origin to $h$ sends $r$ to $r-R_{\mu_\xi}(h)$ and $K^0$ to $K^0+R_{\mu_\xi}(h)-R_{\nu_\xi}(h)$, so the second rank shifts by $-R_{\nu_\xi}(h)$ as required. For two cuts $a<b$ the rightward mass crossing both is at least
$[K_\xi(a)-\nu_\xi((a,b))]_+$, and leftward mass crossing both is at least $[-K_\xi(a)-\mu_\xi((a,b))]_+$. The bounds follow by accounting for endpoints between the cuts. Increasing matching attains both, by comparing the initial and terminal intervals of rank coordinates at the two cuts.

Integrating over the cut separation $b-a>0$ with factor 2 gives the minimum expected squared displacement per length. More explicitly, the expected number crossing both 0 and $h>0$ is the integral of $(|t'-t|-h)_+$ over the per-length displacement law by stationarity. This follows by translating the origin and applying Tonelli, or by disintegrating the expected point-pair measure in coordinates $(t,t'-t)$ whose first factor is Lebesgue measure. Integration in $h$ gives the claimed comparison and implies finite second moment for these sorted matchings for almost every $z$.

## 3. Averaging removes the phase

Use expectation $\mathcal E$ over uniform $\xi$ and $dr$ restricted to $Q_0(r)\in[0,1)$. This has total mass one. In any integral of a nonnegative translation-invariant function of marked positions in the simultaneous matching one may instead anchor **any one** of its positions in $[0,1)$. Indeed the expected joint measure of a position and all relative displacements is translation invariant in its first coordinate, hence factors into Lebesgue measure and the law of the relative displacements. Shifting that coordinate by another relative displacement preserves the integral. This also applies with any fixed mass offsets in either quantile. Under a spatial translation all rank arguments move by their respective cumulative mass shifts, and $K^0$ compensates the difference.

For two fixed real numbers $a,b_0$, put
$$
 U_a=Q_0(r+a),\qquad V_{b_0}=Q_1(r+K^0_\xi+b_0).
$$
The expected squared distance $\mathcal E|U_a-V_{b_0}|^2$ thus equals the cost per unit length of the increasing matching with flux $K^0_\xi+b_0-a$. Likewise $\mathcal E|U_a-U_{b_0}|^2=C_*(b_0-a)$, and the same equality holds with both $U$ replaced by $V$ since $\xi+\theta$ is uniform. For example, after anchoring at $V_a$, set $r'=r+K^0_\xi+a$ at fixed $\xi$. The differential is $dr'=dr$ and the other argument becomes $r'+b_0-a$, so the random offset cancels even though it depends on $\xi$. These identities hold for deterministic offsets. In particular the expectation for the mixed pair is bounded by the original cost when $b_0-a=Bz$ at almost every $z$.

Now take $a,b_0$ independent centered Gaussians of variance $B^2/2$, independent of the anchor. Conditional on the anchor, the expected squared distance of the mixed pair is the sum of its two conditional variances plus the square of the difference of the conditional means. It is at least half the sum of the two same-family expected squared distances, using independent draws for each. The linear quantile increment bound justifies this calculation for each anchor with finite $K^0_\xi$. After averaging over the anchor and using $b_0-a\sim BZ$, we obtain (4). In particular no assertion about a continuous primitive along a dense torus line is needed.

## 4. Continuity of the self cost

Formula (3) makes sense also at rational directions. It is continuous under convergence of $[u,d],x,\sigma,a$ to nonsingular data with $x,\sigma>0$. Indeed for almost every common phase the point measures converge vaguely by lattice convergence, using the uniform Gaussian tail bound and avoiding the null set of atoms at the cuts 0 and 1. Cumulative functions converge at continuity cuts and generalized inverses converge at their continuity levels, including moving levels tending to such a point. The anchored rank intervals are bounded and their endpoints converge. The quantile increment bound and dominated convergence prove continuity, even with merged atoms. These bounds also justify averaging over a Gaussian choice of $a$ with converging scale.

When the rows are $(0,H),(1/(xH),\eta)$, (2) has period $\ell=x|H|$. Conditional on the uniform first phase $s$, its atoms over a period are those in (2) of [the main proof](SOLUTION.md) up to a translation, with total mass $\ell f(s)$. The second phase is a uniform spatial shift. Thus for this rational matrix (3) is the average over $s$ with weight $f(s)$ of the per-particle cost of the quantile shift by $a/(\ell f(s))$ in probability coordinates. It corresponds to unnormalized cut flux $a$, not to displacement mean $a$ in each fiber.
