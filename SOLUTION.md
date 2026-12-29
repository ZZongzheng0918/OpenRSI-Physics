# A size-independent variational limit for erasure with two spin gaps

Full solution claim under the variational alternative in [PC-91312](https://github.com/OpenRSI-Foundation/physics-commons/issues/12090). Use the units, error tolerance, bath and arbitrary joint unitary of [the statement](problem.json). Write $b=\log 2$. The problem and the fluctuation-law reduction are due to X. Zhang and Z. Cui in their [supporting note](https://github.com/DelicateNorman/two-gap-erasure/blob/80aab1cfa836b08a02a11ab8c29e885b3fd8df29/proof.md), especially §§2–4. I include the reduction needed below. The new steps concern the limiting transport, attainment by periodic approximations and equality of the two asymptotic bounds.

**Theorem.** $L_2(n)$ converges to the infimum in (4) below. The expression uses integers, real parameters, Gaussian sums and a quantile on a circle lifted to the line. It contains no bath size or limiting sequence of unitary optimizations. It is an exact variational characterization in the sense of the question. No numerical evaluation of the minimizing parameters is claimed. The [optional upper bound](upper5.md) and [audit](AUDIT.md) are separate from the proof of convergence.

## 1. The variational problem

Take integers $q,j\ge1$, $p\ge0$, $\gcd(p,q)=1$, and real parameters
$$
 0<\rho<1,\qquad H\ne0,\qquad D,\eta\in\mathbb R .
$$
If $p=0$ require $H>0$. Put
$$
 x=bq/j,\quad y=xp/q,\quad v(t)=1/(4\cosh^2(t/2)),\quad
 \alpha=\rho v(x),\quad \delta=(1-\rho)v(y),\quad A=x^2\alpha+y^2\delta,
$$
$$
 B=b/\sqrt A,\quad \lambda=y\delta/\sqrt A,\quad
 \sigma^2=\delta-\lambda^2=x^2\alpha\delta/A .
$$
Let $r$ satisfy $-pr\equiv1\bmod q$, taking $r=0$ if $q=1$. Write
$$
 \ell=x|H|,\qquad \theta=rj/q+D/H\pmod1,\qquad c=-xH\theta .
$$
Any representative of $\theta$ gives the same cost.

Let $g_\sigma$ be the centered Gaussian density of variance $\sigma^2$. For $0\le s<1$ set
$$
 v_l=(s+l)/H,\qquad f(s)=\sum_{l\in\mathbb Z}g_\sigma(v_l)/|H|.
$$
It is a strictly positive periodic density. For $z\in\mathbb R$, define the real periodic function $k_z$ by its Fourier coefficients, using the **positive** sign in the integral:
$$
 \int_0^1 e^{2\pi i m s} k_z(s)\,ds
 =
 e^{-2\pi^2m^2H^2\sigma^2}
 \frac{Bz+2\pi i m(qD-H\lambda B)}{1-2\pi i m q/x}
 \qquad(m\in\mathbb Z).                                      \tag{1}
$$
The Gaussian factor ensures absolute convergence. Set $a_z(s)=k_z(s)/f(s)$.

Take the probability on a circle of circumference $\ell$ with atoms
$$
 \text{position }xH\eta v_l\bmod\ell,\qquad
 \text{weight }\frac{g_\sigma(v_l)}{|H|f(s)}.                 \tag{2}
$$
Use a nondecreasing quantile $Q_s$ on $[0,1)$ after cutting the circle at zero, then extend by $Q_s(t+1)=Q_s(t)+\ell$. Choices at endpoints have no effect. Set
$$
 \mathcal C(s,z)=\int_0^1
 \left[Q_s\!\left(t+\frac{a_z(s)-c}{\ell}\right)+c-Q_s(t)\right]^2\,dt .
                                                                    \tag{3}
$$
The claimed answer is
$$
 \boxed{\displaystyle
 \inf_{p,q,j,\rho,H,D,\eta}
 \frac12\int_{\mathbb R} g_1(z)\,dz\int_0^1 f(s)\,\mathcal C(s,z)\,ds .}       \tag{4}
$$
This infimum is finite, for example at $p=q=j=1,\rho=1/2,H=1,D=\eta=0$, since the quantile differences in (3) deviate from their mean by at most $2\ell$. The formula permits degeneracies of the atom positions.

**Proof structure.** Extract a limiting lattice from any bounded-cost sequence (§2). If its time direction is rational, a conditional first moment is forced by the Gibbs relation. The least cost with this moment is a sorted quantile shift (§3). Every fixed template occurs along **all** large bath sizes (§4). For an irrational time direction, a stationary one-dimensional rearrangement and a Gaussian averaging inequality remove an arbitrary phase offset. The resulting cost is approximated by templates (§5 and the [transport lemma](transport5.md)). This last step is needed because lower bounds from individual resonances alone need not be simultaneously attainable.

## 2. Compactness and a transport constraint

Consider a sequence with $n(Q-b)$ bounded above. Put $\epsilon=n^{-4}$. In the input basis and output energy basis use the laws
$$
 P_{ij}=p_i|U_{ji}|^2,\qquad R_{ij}=r_j|U_{ji}|^2
$$
with input eigenvalues $p_i$ and reference eigenvalues $r_j$ of
$\operatorname{diag}(1-\epsilon,\epsilon)\otimes\tau$. Restrict to the common support where $|U_{ji}|^2>0$. Both are probability laws by unitarity. Under $P$ the output marginal gives exactly the measured populations, even if the final density matrix has coherences. Under $R$ the output marginal is exactly the reference. Here $P,R$ denote laws only in this section. Let $E,F$ be the input and output bath energies. Under $P$ write
$$
 W=\log(P/R)=F-E-b-\log r^S_{\rm out},\qquad T_n=\sqrt n\,W .
$$
Then $\mathbb E e^{-W}=1$ and
$\mathbb E(e^{-W}-1+W)=\mathbb E W=Q-b+O(\epsilon\log n)$ by the error constraint. Thus $\mathbb E W\ge0$, the two laws differ in total variation by $O(n^{-1/2})$ by Pinsker's inequality, and $T_n$ is tight and uniformly integrable in first moment. Indeed the convex remainder controls $W^2$ on $|W|\le1$ and $|W|$ outside, so the contribution to $\mathbb E|T_n|$ from the latter set tends to zero. Along any subsequence on which the joint variables under consideration converge weakly, with the lower limit taken on that subsequence,
$$
 \liminf n(Q-b)\ \ge\ \tfrac12\mathbb E T^2                 \tag{5}
$$
by truncation on bounded $T_n$ intervals. In detail, multiply the nonnegative remainder by any continuous cutoff equal to one on $[-M,M]$ and zero outside $[-2M,2M]$ in the scaled variable. On this compact set $n(e^{-T_n/\sqrt n}-1+T_n/\sqrt n)=T_n^2/2+O_M(n^{-1/2})$. Pass to the weak limit first, then send $M$ to infinity. No uniform upper bound for individual gaps is assumed.

Label the species by $x_n,y_n$, with counts $k_n,n-k_n$, and use the definitions of $\alpha,\delta,A$ from §1 at these parameters and $\rho_n=k_n/n$. Order them so $x_n^2\alpha_n\ge A_n/2$. Pass to limits of the bounded variance contributions. Under the input law let $K,J$ count excitations and write $\bar K,\bar J$ for their means, $\mu=\mathbb E E$. The centered sum $(E-\mu)/\sqrt n$ has a normal limit with variance $A=\lim A_n$, also allowing zero. This follows by the uniform third absolute moment bound for a centered one-spin energy, since $t^3 e^{-t}$ is bounded.

For $|t|=O(\sqrt n)$,
$$
 \mathbb E e^{it(E-\mu)}\big(e^{(-1+it)W}-e^{-itb}\big)
 =O((1+|t|)\epsilon).                                      \tag{6}
$$
Indeed the first term changes law to $R$, giving the reference factor $(1-\epsilon)^{1-it}+\epsilon^{1-it}$ times the second term. For $t=o(\sqrt n)$ one may replace the exponential in parentheses by $1+(-1+it)W$ at additive cost $o((1+|t|)/\sqrt n)$ in this identity. Expand $e^{-W}=1-W+(e^{-W}-1+W)$ and use uniform integrability for $|T_n|\min(1,|tW|)$. Taking $t=\xi/\sqrt n$ gives
$$
 \mathbb E(e^{i\xi Z'}T)=i\xi b\, e^{-A\xi^2/2},\qquad Z'=\lim (E-\mu)/\sqrt n
$$
in distributional notation. This excludes $A=0$. For $Z=Z'/\sqrt A$, Fourier uniqueness yields $\mathbb E(T\mid Z)=BZ$. Hence $x_n$ is bounded above and away from zero, and $\alpha_n$ is bounded below.

For later use, the linearized identity can be written explicitly. With $C_n(t)=\exp(it(E-\mu))$, for every real sequence $t=o(\sqrt n)$ it reads
$$
 \mathbb E[C_n(t)T_n]=
  \frac{\sqrt n(1-e^{-itb})}{1-it}\,\mathbb E C_n(t)+o(1).
$$
Indeed the error in the product expansion is bounded in expectation by a constant times $\mathbb E(e^{-W}-1+W)+(1+|t|)\mathbb E[|W|\min\{1,|tW|\}]$. The second expectation is $o(n^{-1/2})$ by uniform integrability, since $tW\to0$ in probability. This bound is uniform along each such sequence.

We use the following exclusion. There cannot be positive integers $m_n=o(\sqrt n)$ and integers $l_n$ with
$$
 \sqrt{n\delta_n}\, |m_n y_n/x_n-l_n|\longrightarrow0 .
$$
Otherwise at $t_n=2\pi m_n/x_n$ the phase $e^{it_n(E-\mu)}$ differs in $L^2$ from a deterministic unit complex number by $o(1)$, by the variance of $J$. Pass to a limit $t_*\in(0,\infty]$. By (6) and its linearization, $\sqrt n(1-e^{-it_nb})/(1-it_n)$ is bounded and its limit is $\mathbb E T=0$. At $t_n+\xi/\sqrt{nA_n}$ the same quotient tends to $i\xi B/(1-it_*)$, with reciprocal zero at infinity. To see this, split $1-e^{-ib(t_n+\Delta t)}$ into $1-e^{-ibt_n}$ and $e^{-ibt_n}(1-e^{-ib\Delta t})$, where $\Delta t=\xi/\sqrt{nA_n}$. The first part gives a vanishing quotient, and $e^{-ibt_n}\to1$ because $t_n=o(\sqrt n)$. Cancel the deterministic phase and use (6) again. Replacing any bounded phase factor by an $o_P(1)$ perturbation bounded in modulus makes an $o(1)$ change in the pairing with $T_n$ by uniform integrability. This contradicts $\mathbb E(e^{i\xi Z}T)=i\xi B e^{-\xi^2/2}$ since $t_*\ne0$.

Consequently $\delta_n$ is bounded away from zero. If it tended to zero along a subsequence, choose integers $M=o(\sqrt n)$ with $\sqrt{n\delta_n}=o(M)$ and $M\to\infty$. The pigeonhole bound supplies $1\le m\le M$ with $\|m y_n/x_n\|_{\mathbb R/\mathbb Z}\le1/M$, contradicting the exclusion. Both species now have positive limiting fractions and bounded gaps after extraction. Allow $y=0$.

Choose an integer basis $(m_i,l_i)_{i=1,2}$ of determinant one and put
$$
 u_{i,n}=\frac{m_i}{x_n\sqrt n},\qquad
 d_{i,n}=\sqrt n(m_i y_n/x_n-l_i),\qquad
 \theta_{i,n}=m_i b/x_n\bmod1 .                             \tag{7}
$$
The first two columns have determinant $-1/x_n$. The lattice of rows has shortest length bounded below by the exclusion (change sign if necessary). Indeed a vanishing vector would have $m=o(\sqrt n)$, and if $m=0$ the second coordinate has magnitude at least $\sqrt n$ for a nonzero row. The integer exclusion applies on any further subsequence. It has a bounded basis. Indeed two-dimensional pigeonholing as above with $M$ of order $\sqrt n$ gives a bounded nonzero vector. Complete a shortest primitive vector to an oriented basis and reduce the parallel component of the second modulo the first. The perpendicular component is bounded by covolume divided by shortest length. After extraction the columns and phase converge to $u,d,\theta$ with $\det[u,d]=-1/x$.

Write $Z_n=(E-\mu)/\sqrt{nA_n}$ and $V_n=(J-\bar J)/\sqrt n-\lambda_n Z_n$. Under $P$ the limits $Z,V$ are independent normals of variances $1,\sigma^2$. With the output counts and the same centering, the analogous variables have the same limiting joint law by total variation. Their first coordinate also tends jointly to the **same** $Z$ because $F-E=b+O_P(1/\sqrt n)$. Denote the second limit by $V'$. Subtract the integer parts in the two rows of (7) for the difference of input and output counts. Since the output system label is zero with probability tending to one, this gives
$$
             dV+uT+\theta=dV'\pmod{\mathbb Z^2},
 \qquad \mathbb E(T\mid Z)=BZ.                             \tag{8}
$$
For example, the $i$th row evaluates $m_i(F-E)/x_n$ modulo one as $(m_i y_n/x_n-l_i)(J_{\rm out}-J)$. The substitution $F-E=b+T_n/\sqrt n+\log(1-\epsilon)$ is valid off an event of probability $O(\epsilon)$, and $m_i=O(\sqrt n)$ makes the last phase error vanish. This holds jointly after taking a subsequence. Each of $V,V'$ conditional on $Z$ has density $g_\sigma$. Any fixed change of rows by $\mathrm{SL}_2(\mathbb Z)$ preserves the conclusions.

## 3. Rational time directions

Suppose there is a nonzero integer row annihilating $u$. By a fixed unimodular change put $u_1=0$. We may take $q_n=m_1>0$ along a subsequence by changing both signs together. Indeed $m_1=0$ would force $l_1=0$ by boundedness. Write $p_n=l_1$, $H_n=d_{1,n}\to H\ne0$, $d_{2,n}\to\eta$. Then $q_n=o(\sqrt n)$, $\gcd(q_n,p_n)=1$, $p_n\ge0$ eventually,
$$
 q_n y_n/x_n=p_n+H_n/\sqrt n,\qquad
 m_2 H_n/\sqrt n=1+q_n d_{2,n}/\sqrt n,\qquad u_2=1/(xH).
$$

### The extra information from slow frequencies

Take
$$
 t_n=2\pi q_n/x_n - 2\pi H_n\lambda_n/\sqrt{nA_n}.
$$
Up to a deterministic phase, $e^{it_n(E-\mu)}=e^{2\pi i H_n V_n}$. The modulus of its expectation tends to $e^{-2\pi^2H^2\sigma^2}>0$ by the Gaussian limit for $V_n$. Using (6) as in §2 gives
$\sqrt n|1-e^{-it_n b}|=O(1+q_n)$. Thus with $j_n$ the nearest integer to $q_n b/x_n$,
$$
 b/x_n=j_n/q_n+D_n/\sqrt n,\qquad D_n\to D
$$
along a subsequence. Here $j_n\ge1$ eventually, because $q_n b/x_n$ stays bounded away from zero and its distance to an integer tends to zero. Extract $\kappa=\lim(m_2 j_n/q_n\bmod1)$ on the circle. Consequently $\theta_1=0$ and $\theta_2=\kappa+D/H\bmod1$.

Write $s=HV\bmod1$. Its conditional density given $Z$ is $f$. The conditional signed measure $\mathbb E[T\,{\bf1}_{s\in ds}\mid Z=z]$ equals $k_z(s)\,ds$ from (1) for $q=\lim q_n$, permitting $q=\infty$. In the latter case the fraction in (1) is $-xD$ for $m\ne0$ and $Bz$ at $m=0$.

Indeed use (6) at $m t_n+\xi/\sqrt{nA_n}$ and divide by the deterministic phase. For $m\ne0$, the linearized right-hand multiplier of the characteristic function is
$$
 \frac{\sqrt n(1-\exp[-ib(m t_n+\xi/\sqrt{nA_n})])}
      {1-i(m t_n+\xi/\sqrt{nA_n})}
 =
 \frac{2\pi i m(q_n D_n-H_n\lambda_n B_n)+i\xi B_n}
      {1-2\pi i m q_n/x_n}+o(1).
$$
The second-order numerator error after division is $O((1+q_n)/\sqrt n)$. Independence in the limit and the Gaussian transform $i\xi e^{-\xi^2/2}$ for the first moment give the claim by Fourier uniqueness in $z$ and then on the circle. The zero Fourier coefficient follows from (8). These Fourier identities hold simultaneously for all integer $m$ outside a common null set of $z$, since there are countably many coefficients.

### The periodic lower bound

Condition on $s,z$. The two transverse marks $V,V'$ both have probabilities (2) on the $v_l$, since their wrapped first coordinates in (8) agree. The second coordinate of (8) says that $T$ moves the input position to the output position shifted by $c=-xH\theta_2$, modulo $\ell$, and its conditional mean is $a_z(s)$. The least squared displacement is (3).

For clarity, repeat the probability measures periodically on the line, scaling mass to $\ell$ per period. Any coupling with lifts repeats to a periodic plan. Its signed flux through a cut is mass crossing rightward minus mass crossing leftward. Its mean over one period equals the mean displacement, by integrating the swept lengths. Its increment between two cuts is the source mass between the cuts minus the target mass there, so it is determined by the mean. For two ordered cuts $a<b$, mass crossing both rightward is at least the positive part of flux at $a$ minus target mass in $(a,b)$, and leftward at least the positive part of minus flux at $a$ minus source mass there. These bounds are attained by matching the line measures in increasing order with the prescribed flux. The matching in (3) has that mean since $Q_s(t)-\ell t$ is periodic. Integrating the two bounds over cuts gives the comparison of squared distances, using $d^2=2\int_{0<a<b<|d|}da\,db$. One may take the first cut in one period and integrate the separation from zero to infinity. Atomic endpoints have no effect on cut integrals. This also proves equality for any increasing plan with the prescribed mean, including split atoms.

If $q_n$ stays bounded, pass to fixed $p,q,j$. The parameters in §1 are then obtained directly, since $m_2\equiv r\bmod q$. When $q_n\to\infty$, take the sequence of **templates** with integers $p_n,q_n,j_n$, fixed $H,\rho,D,\eta$, and use $x^{(n)}=b q_n/j_n$, $y^{(n)}=x^{(n)}p_n/q_n$ in their coefficients. They converge to $x,y$. The restriction on the sign of $H$ if $p_n=0$ is automatic. These costs converge to the same periodic lower bound with $q=\infty$ and the extracted $\kappa$.

To see continuity, the Gaussian Fourier sums converge uniformly for bounded $z$, and $f$ stays bounded below. At each $s$ the circle probabilities converge weakly by the summable tails of (2), rescaling to unit circumference. Choose a common cut with no limiting atom. Such recutting only translates the mass coordinate and the physical origin, leaving (3) unchanged. Quantiles converge at continuity points, also for converging arguments avoiding the limiting jumps. The integrand after taking the integral in $t$ is bounded by a constant times $1+z^2$ locally in the parameters, so dominated convergence applies. Thus (5) gives a lower bound by (4) throughout the rational case.

## 4. Realization of every fixed template

Fix a template. For this construction use its given labels, without the ordering used for compactness in §2. The fixed positive values of $x,\alpha,\delta$ already give the nondegeneracy needed for the central limit and Fourier calculations. Take $k_n$ nearest $\rho n$ and $m_2\equiv r\bmod q$ nearest $\sqrt n/H$. Put $l_2=(pm_2+1)/q$ and
$$
 H_n=(\sqrt n+q\eta)/m_2,\quad
 b/x_n=j/q+D/\sqrt n,\qquad y_n/x_n=p/q+H_n/(q\sqrt n).
$$
These are admissible gaps for all sufficiently large $n$. The rows $(q,p),(m_2,l_2)$ give exactly $d_{1,n}=H_n,d_{2,n}=\eta$ and all required limiting phases. Use the permutation sorting decreasing input population into the system-zero block by increasing bath energy, followed by the system-one block in the same order. The [uniform rank estimate](periodic5_rank.md) proves feasibility, uniform integrability of the squared scaled displacements and equality in (5) along convergent subsequences.

It remains important to show that sorting before passage to the limit still gives the optimal **conditional** lift. Weak limits alone need not have that property. Here the local rank offset is deterministic by the [flux estimate](periodic5_flux.md). We give the details.

Take a central input count pair $(K,J)$ converging in standardized coordinates to $z,v$, and write $e=x_nK+y_n J$. Use local physical coordinates $t=\sqrt n(E_{\rm local}-e)$ for inputs and $t=\sqrt n(F_{\rm local}-e-b)$ for outputs. Assign each input bath state one unit of count and each output bath state in system zero half a unit. This represents the twofold input copy and the rank permutation exactly, allowing half units to be split. Multiply both measures by
$$
              n/(\mathcal Z_1 e^e g_{\sqrt A}(\sqrt A z)),
$$
where $\mathcal Z_1$ is the actual bath partition function.

On compact $t$ intervals these local measures converge vaguely to periodic line measures. The source has atoms
$$
 (t,w):\quad ut=d(w-v)\pmod1,\qquad \text{mass }xg_\sigma(w),
$$
and the target has $ut+\theta=d(w-v)\pmod1$ with the same masses. Coincident masses add. In fact for any integer count shift $(i,j')$ the rescaled energy $t=\sqrt n(x_n i+y_n j')$ and mark shift $j'/\sqrt n$ satisfy $u_n t-d_n j'/\sqrt n\in\mathbb Z^2$. Conversely every integer vector here gives exactly one count shift by unimodularity. Subtracting $\sqrt n b$ for targets gives the stated phase. The matrices are nonsingular with bounded inverses, so each bounded rectangle in time and mark has only boundedly many such lattice points, varying continuously after choosing convergent phase representatives. The local binomial limit gives mass $xg_\sigma(w)$, since the Jacobian from the two centered count coordinates to energy divided by $\sqrt n$ and the second count is $x$, and $e^b/2=1$ for targets. To justify passing to unbounded marks, the product count probabilities are bounded by $C n^{-1}\exp[-c_0((K-\bar K)^2+(J-\bar J)^2)/n]$ with constants uniform in this fixed template, by Stirling in the interior and exponential tails outside. Sum over unit mark strips using the uniform lattice count. On every period the limiting mass is $\ell f(s)$ with $s=Hv\bmod1$.

Take integers $k,l$ with $qk+pl=j$. A fixed count translation by $(k,l)$ has energy $d_n^*=x_n k+y_n l$ and $\sqrt n(d_n^*-b)\to \tau=x(lH/q-D)$. At a local cut $t_0$ use the input cumulative rank up to $e+t_0/\sqrt n$ and the output cumulative rank up to $e+t_0/\sqrt n+d_n^*$. In the normalization above their difference tends to a number depending only on $z,s$, by [the flux lemma](periodic5_flux.md) with the raw energy variable $\sqrt A z$ and phase $s+H\lambda z\bmod1$. In that appendix $\lambda$ is the scalar called $\tau$ here. Its density subscript denotes variance, whereas $g$ in the main text is indexed by standard deviation. The phase formula follows from $qe/x_n=qK+pJ+H_nJ/\sqrt n$. Moving the cut by $t_0/\sqrt n$ for bounded $t_0$ changes the raw energy argument by $O(n^{-1})$ and the phase modulo one by $O(n^{-1/2})$. The normalization factor relating (1) of the flux lemma to the local counts tends to $1/g_{\sqrt A}(\sqrt A z)$, since the additional exponential is $e^{t_0/\sqrt n}$. This proves the asserted independence of the local cut.

In particular, for any input atom at local coordinate $t$ and its translated output at $t+\tau$, the difference of their cumulative ranks just to the left is this same number when interpreted at continuity cuts approaching $t$ from below. Equivalently, the translated output measure is the source measure shifted by $\tau$, and the **relative mass shift in the increasing matching is constant**. Indeed $l\equiv-rj\bmod q$, so $\tau=c\bmod\ell$. To avoid any convention at atoms, choose one continuity cut for the source and its translated cut for the target. Measure the rank coordinates of both line measures from these two cuts. Both cumulative functions converge at all continuity points by the preceding local convergence, and their relative additive constant converges by the flux lemma. The limiting quantile matching follows by generalized inverse convergence away from the countable jump levels. These assertions hold also for repeated atoms and dense countable supports.

Here is an explicit way to pass this local statement to the law sampled by the input. Within a count block ties can be ordered uniformly at random or by consecutive subblocks, as the input probabilities there agree. In case several limiting atoms coincide, different microscopic subblocks need not individually sample the full assembled atom. Group by the phase $s$ and $z$ as follows. Choose a random local window by integrating over **all real energy centers** $e_0$ with Lebesgue measure. For any bounded continuous test of $Z_n,T_n$ with compact support in $Z_n$ and any continuous, compactly supported window $\chi$ of integral one, insert the identity
$$
  1=\sqrt n\int \chi(\sqrt n(E-e_0))\,de_0 .
$$
The rank convergence just proved works for an arbitrary real $e_0$ as well. Choose a nearby count pair as anchor. A uniformly bounded time and centered mark displacement is always possible by rounding in the bounded lattice basis, with counts in the interior. More explicitly, take the real counts with energy $e_0$ and standardized transverse mark zero. Their distance to the count boundaries is of order $n$. The possible offsets in coordinates $(\sqrt n(E-e_0),(J-J_0)/\sqrt n)$ are an affine lattice with defining matrix $[u_n,-d_n]$ by the count-shift calculation above. Rounding its affine integer coordinates at the origin gives bounded offsets since the inverse matrices are uniformly bounded. The resulting $O(\sqrt n)$ changes in both real counts are admissible. On subsequences with fixed limiting $z,s$, where $s=(qe_0/x_n-H_n\bar J/\sqrt n-H_n\lambda_n Z_n(e_0))\bmod1$, the local measures and their matching are the periodic ones above up to a **common translation in time**. Such translation may depend on the subsequence. No uniform distribution of this translation is required.

Specifically use a nonnegative window whose translates by $\ell$ sum identically to $1/\ell$, for instance $\chi(t)=(1-|t|/\ell)_+/\ell$. The window integral of any displacement test for the limiting plan is exactly its per-length period average, independently of the translation. To justify convergence of that window integral, use rank as integration variable between continuity cuts enclosing the compact support of the window. The rank intervals are uniformly bounded and the two increasing quantiles converge almost everywhere there. The output quantiles remain in a bounded time interval because the limiting measure has positive mass in each period and the relative offset is bounded. The result is consequently valid for the entire assembled atom, not just for one input subblock.

The limiting window integral is continuous in the limiting $s,z$ by the same quantile argument and the continuous rank offset. The offset uses the two translated cuts and is independent of the anchor. Compactness therefore gives convergence uniformly for bounded $z$ in this moving-coordinate description. To convert counts to probabilities, multiply by $e^{-E}/\mathcal Z_1$ relative to the unscaled count, which on the window is $(1+o(1))e^{-e_0}/\mathcal Z_1$. Inserting the identity above and changing $e_0=\mu+\sqrt{nA_n}\,z$ leaves the density factor $g_1(z)$ multiplying the per-length average. The phase $s$ now runs affinely with slope $q\sqrt{nA_n}/x_n-H_n\lambda_n\to\infty$, hence averages uniformly over the unit circle by partitioning into full turns. One may include a continuous periodic test of $s$ throughout, since the input phase differs from the center phase by $o(1)$ on each window.

In formulas, if $\Gamma$ denotes the normalized input rank minus the translated output rank as defined below, the per-length integral of a bounded continuous displacement test $\psi$ is
$$
 f(s)\int_0^1 \psi\left(Q_s(t+\Gamma/(\ell f(s)))+\tau-Q_s(t)\right)\,dt .
$$
Thus its total mass is $f(s)$ and its normalized mean is $\tau+\Gamma/f(s)$. Replacing $\tau$ by $c$ adds an integer number of periods to the physical shift, compensated by the opposite integer shift in the quantile argument.

This proves that conditional on $s,z$ the limit is an increasing periodic matching with mass density $f(s)$, and no mixture of different rank offsets occurs. Its conditional displacement mean must be $a_z(s)$ by §3 and uniform integrability. Therefore its conditional second moment is exactly (3). The rank estimate controls the tails. We have proved along **all** $n$ that this template has the cost in (4) before taking the infimum.

**Independent sign and normalization check.** One can obtain the mean in §4 directly. Put $G_0=g_{\sqrt A}(\sqrt A z)$ and $\Gamma=\mathcal F_{k,l}(\sqrt A z,s+H\lambda z)/G_0$ in the notation of the flux lemma. Equal input and translated output local measures have rank offset $\Gamma$, so the conditional mean is $\tau+\Gamma/f(s)$. Indeed translating by $\tau$ matches the measures with no rank offset, and shifting by an additional $\Gamma$ changes the mean by $\Gamma/f(s)$. In the flux integral substitute the raw second count variable $v=V+\lambda z$. Its Gaussian product becomes $xG_0 g_\sigma(V)$ and its linear factor is $Bz-\tau+(l-\lambda B)V/\sigma^2$. Integrating against the positive Fourier character in $s$ gives
$$
 \widehat\Gamma_m=e^{-2\pi^2m^2H^2\sigma^2}
 \frac{Bz-\tau+2\pi i m H(l-\lambda B)}{1-2\pi i m q/x}.
$$
Here the periodic exponential kernel has coefficient $(x/q-2\pi i m)^{-1}$. Thus $\tau f+\Gamma=k_z$ exactly, also at a tie. This provides a direct route to the mean with no conditional weak-limit inference.

## 5. Irrational time directions and conclusion

Suppose now no nonzero integer row kills $u$. The [stationary transport lemma](transport5.md) applies to (8). It gives a lower bound
$$
            \tfrac12 \mathbb E_Z C_*(BZ)
$$
for (5), with $C_*$ defined there for $[u,d],x,\sigma$. It remains to compare this bound to (4). This comparison uses two successive approximations, both within parameter space. There is no need for uniformity of the finite-bath rank bounds in the template integers.

Approximate $[u,d]$ by matrices of the same determinant that, after changing integer rows, are of the form
$$
        \begin{pmatrix}0&H\\ 1/(xH)&\eta\end{pmatrix},
         \qquad H>0 .
$$
This is [density lemma 2](density5.md). The self cost is continuous in these matrices by §4 of the transport lemma and unchanged by unimodular row operations, which preserve Haar probability. Now **fix** one of these triangular matrices. Keep $\rho,H,\eta$ fixed, choose $D=0$, and take the template integers from [density lemma 1](density5.md) so $x',y'\to x,y$, $q\to\infty$ and $\kappa\to0$. All Gaussian parameters converge and $c\to0$. For every $m\ne0$ the Fourier coefficient in (1) tends to zero since $D=0$. Hence $k_z(s)\to Bz$, with the same bounds and quantile continuity as at the end of §3. The conditional displacement mean tends to $Bz/f(s)$. This is precisely the shift of **unnormalized** mass $Bz$ in the triangular self cost by §4 of the transport lemma. Thus the template costs tend to half the Gaussian average of that self cost. Taking the triangular approximation to the original matrix proves that (4) is at most the bound in the irrational case as well.

Finally §4 gives $\limsup L_2(n)$ at most (4) by fixing each template in turn. In particular feasible bounded-cost sequences exist. Choose near minimizers on a subsequence approaching the lower limit. The fluctuation argument bounds the scaled cost below by $-o(1)$, and §2 yields convergent parameter and coupling subsequences. The rational and irrational arguments both give $\liminf L_2(n)$ at least (4). This proves the claimed limit for arbitrary allowed operations and gap sequences.
