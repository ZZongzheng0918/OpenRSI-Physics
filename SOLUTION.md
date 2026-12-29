# Repeating the half-stroke strictly increases the minimum effort

Zongzheng Zhang · Tsinghua University

**Theorem (PC-91296).** In the [specified three-link model](https://openrsi.foundation/openrsi-physics/commons/p/PC-091296/), with $T=\pi/2$, $|x(T)|=1/100$, free terminal $y,\theta$ and free initial shape, one has
$$
               0<J_{\rm all}<J_{\rm repeat}<0.026935 .
$$
Both minima are over real closed $H^1$ shapes as stated in the problem. The additional restriction defining the second minimum is equality after the time shift $\tau=T/2$. The proof below includes the linked lemmas and uses exact polynomial inequalities and verified numerical integration. It yields qualitative strictness without a numerical lower bound on the gap.

## 1. Preliminaries and existence

The physical model is due to [Attanasi, Napoli and Zoppello](https://arxiv.org/abs/2608.02777v3). [Xinglang Zhang and Zhiqing Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/11659) posed the problem. Their [supporting analysis](https://github.com/DelicateNorman/odd-swimmer-locking/blob/866f232b5812b29cb4871fe5a170659f90ea574c/proof.md) proves existence and gives a conditional endpoint test and an initial feasible bound. We recall existence to specify the compactness argument used here.

**Concurrent partial result.** [Yue Ma, #13107](https://github.com/OpenRSI-Foundation/physics-commons/issues/13107) and its [pinned proof](https://github.com/yuema137/physics-commons-tasks/blob/59795ba08024419cd79687a5c3ade74c48453483/results/pc-091296-swim-frame/PC-91296.txt) also give the necessary pure horizontal half-translation with zero lifted turn. We supply the argument here for completeness and claim no priority for that condition. The additional steps required for strictness are the constraints at every heading return, the return-cluster estimate, and the incompatible lower and upper bounds on the same velocity defect in §§3–4.

Let $z=(s,d)=((\alpha_-+\alpha_+)/2,(\alpha_--\alpha_+)/2)$. In these coordinates elimination of force and torque gives a body connection and the command $u_z=z+L^TD(z)\dot z/\kappa$, with $L,D,\kappa$ defined from the rod drag in [Lemma A, §1](proof.md). The full cost is $\int |u_z|^2$. By the [validated repeated trial](trial.md), a repeating competitor has $x(T)=-1/100$ and cost strictly below $0.026935$. This uses a scale bracket, continuity and a uniform interval cost enclosure. The optional second trial plays no role in the proof.

For either admissible class, take a minimizing sequence with this cost ceiling. The global differential inequality of [Lemma A, §2](proof.md) integrated over the full period gives a common uniform bound on $z$, regardless of the starting shape. On this compact shape range $D^{-1}$ is bounded and $\dot z=D^{-1}L(u_z-z)$ is bounded in $L^2$. Pass to a weak $H^1$ and uniformly convergent subsequence. Closure and any repetition constraint pass to the limit. The connection times the shape velocity converges weakly in $L^2$ by uniform convergence of the coefficients. Integration gives pointwise convergence of the heading, uniform by the common Hölder bound. Rotation then gives weak convergence of the physical translation rate, hence convergence of the endpoint. The commands converge weakly as well, giving lower semicontinuity of cost. Both minima exist. Zero cost forces $z=0$ by the same global inequality, which is infeasible.

Since the repeating class is contained in the unrestricted one, equality of their minima would make any repeating minimizer an unrestricted minimizer. Assume this and fix such a common minimizer for the rest of the proof. Locally the nonzero signed horizontal endpoint is fixed.

## 2. Necessary geometry at a common minimizer

1. [Lemma A](proof.md) localizes the repeated minimizer to $|\alpha_\pm|<.60$ and proves $DJ[z]>0$ in the radial shape direction before fixing the endpoint.
2. [Lemma B](endpoint.md) treats both the singular and regular endpoint cases. The first-half pose must have rotation equal to the identity and zero lateral displacement. The key is a curvature wedge of definite sign. If the transported curvature lies in one line, the closed shape retraces a graph and reconstructs the identity pose. In the regular case analyticity extends the relation between copies through the midpoint. Thus the pure horizontal half-translation has $|x_h|=1/200$.
3. [Lemma C](phase.md) bounds the heading variation, excluding a lifted winding. It proves independence of the horizontal and angular endpoint differentials by a rotated wedge. In particular the unrestricted multiplier exists and the shape is analytic on the circle. In what follows the convention is $DJ+\lambda D x(T)=0$. Rephasing a common minimizer at any zero of its heading preserves feasibility and forces $y=0$ there. The exact endpoint correction by two smooth directions gives $|y|=O(|\theta|)$ near each such return. Thus a stationary heading return has $\dot y=0$ as well. The return set is finite and contains time zero.

## 3. An obstruction from the geometry of returns

All subsequent integrals are over a half-period. Let
$$
 a=.28583,\qquad b=.05293,\quad
 r_1=s+b\dot d,\qquad r_2=d-a\dot s,\quad E=\int(r_1^2+r_2^2).
$$
The [four integral inequalities and Fourier estimates](pure.md) force $x_h=-.005$, $E<.000228$ initially, $|s|<.104$, $|d|<.240$. They also give $.03629<-\int s\dot d<.04490$ and a lower bound $.0685$ for the projected first harmonic. These estimates allow every Fourier mode. All uses of the tighter row in that lemma follow from the repeated trial in §1.

More precisely, for the first Fourier coefficients we use $c_1=(s_1-i d_1/k)/2$ and $S=|c_1|$ with $k=8a$. This splits the signed area exactly. The squared Euclidean norm retains the mixed term in [equation (2)](pure.md). The first calibrated quartic and weighted Cauchy–Schwarz give $\rho=\sqrt{E/\tau}<.0166$ and hence the small shape box. The [second calibration](trial_energy_rho.md) is now valid on that box. It yields
$$
 \rho<.0135,\qquad E<.000144,\qquad .0694<S<.0795 .
$$
These are the bounds used in the remainder of the argument. Neither calibration assumes an Euler–Lagrange multiplier bound.

[The return lemma, §§1–2](returns.md) controls the whole shape by $|s+i d/\sqrt{a/b}|<.112$. The heading after subtracting $2\arctan(7(p-q)/27)$, where $p,q$ are the joint half-angle tangents, has oscillation less than $.00325$. This yields $|\theta|<.26$ and $|y|<.09$ without any multiplier estimate.

[The return lemma, §§3–5](returns.md) then yields
$$
                         \max |r_2|>.085 . \tag{I}
$$
Here is how the zero set enters. A pair of heading returns has equal lateral positions. The integrated rotated connection then bounds the shape chord by a quantity smaller than the first-harmonic chord minus the entire allowable Fourier tail, for separations from $.11\tau$ to $\tau/2$. All returns must lie in a single shorter arc. Reflection of all joint angles if needed makes the heading positive outside that arc. At the minimum of the principal sine wave or at the nearest endpoint of its negative-heading component, the full error estimate gives a point with $\theta\ge0$ and $d<-.099$. The small oscillation bound therefore forces the corrected heading to exceed $.0477$ everywhere. Rolle's theorem on a negative component, or the contact conclusion in §2 when there is none, gives a point with $\dot y=0,\ \theta\le0$. The connection at this point and the constant energy give (I).

## 4. An incompatible bound from stationarity

[The radial multiplier lemma](ratio96.md) uses only the estimates through §3 preceding (I). The horizontal component of the boundary term in the radial displacement variation vanishes because the half-pose is a pure horizontal translation, even though the starting shape is free. Differentiating the composition of two copies gives $\delta x(T)=2\delta x_h$. Two integrated polynomial inequalities bound the unique zero of $\delta J_h+\ell\delta x_h$, giving $2.45<\lambda<3$.

In particular $\lambda\in[2.2,3.3]$, and $\sqrt{a/b}<2.324$ gives $s^2+(d/2.324)^2<.112^2$. Thus every hypothesis of the [Euler–Lagrange estimate](pure_el.md) holds. Eliminating the accelerations isolates $-r_1/a$ in $\dot r_2$. Bounding the remaining terms by the kinetic energy and integrating the variation of $r_2^2$ around the circle gives
$$
 \max r_2^2
 \le .0135^2+.000144(.85+1/(2a))+.012(.256+.122+.12\cdot.093)
 <.073^2 . \tag{II}
$$
This contradicts (I). There is no common minimizer. Existence in §1 now proves the strict inequality at the fixed target. No estimate of the difference between the two trial energies enters the comparison.

## Verification

The [replay guide](README.md) maps all thirteen main computations to the proof. The interval Taylor proof certifies feasibility. The remaining checks use integers, rationals or integer intervals with outward rounding. The runner also checks the [supplementary nonvanishing argument](trial_energy.md), which is unnecessary for the contradiction. The analytic arguments, including existence and the implications of the certificates, require mathematical review.
