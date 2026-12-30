# Signed winding bounds for quarter filling on square tori

Research draft for [PC-91370](problem.json). The new argument is the finite-volume comparison below. It uses the published online **proof ingredients** of Qiwei Zhang, with the dependencies specified here. It does not assume the desired finite-volume result at any size.

**Result.** For $L=4m$, $4\le m\le127$, the minimum over all fields is attained at uniform quarter flux. In fact the minimizing fields have a common face phase $i$ or $-i$, and both straight cycle products are $\xi=(-1)^{m-1}$. Such fields exist by taking unit horizontal hops and vertical hops $i^x$ with constant extra phases in each direction to realize the cycle products. Complex conjugation supplies the other orientation. A separate [finite Laurent certificate](sos18/proof.md) proves the same conclusion for $m=2,3$.

## 1. Precise inputs from the plane comparison

Use the notation of Qiwei Zhang's [spectral comparison and strip estimate, §§1–2](https://github.com/wildfew/square-lattice-flux/blob/49819e9a358c808b685ae2ab2a181737b80f5c7f/research/global-sos.md) and [eight-step certificate, §1](https://github.com/wildfew/square-lattice-flux/blob/49819e9a358c808b685ae2ab2a181737b80f5c7f/research/quarter-ratio.md). The paper is [Lieb's optimal flux problem at quarter filling on the square lattice](https://arxiv.org/abs/2612.30156). Here we use the eight-step inequalities themselves, rather than just the bulk energy conclusion. Their independent verification is outside the new [checker](check.py).

Write $H$ for nearest-neighbor hopping, $K=H^2-4I$, $T$ for the sum of the four straight length-four transports, $D=12I+T$, $R=K^2-D$. Use normalized traces $\tau$ and $\tau_\infty$ on the torus and its periodic lift, respectively. Put $G=\langle\cos^2\Phi\rangle$, $h=\langle 1+\cos(\Phi_f+\Phi_g)\rangle_{f\sim g}$, $d=G+h$. The pair average uses both axes equally. For the slope $a$ of the cited proof, $1.7558798\le a\le1.7558800$, set
$$
 S(z)=\frac{\sqrt{4+\sqrt z}-a}{4},\quad c=S',\quad
 b=\frac{c-S/(2z)}{\sqrt z},\quad \ell=2\sqrt z\,c-3zb,
$$
$$
 \mathcal C=\tau\big[S(D)+c(D)R+b(D)K^3+\ell(D)K\big].
$$
Let $\mathcal C_\infty$ denote the lift expression and $\bar S$ the uniform lift value. The cited scalar majorant and spectral pairing give
$$
 -\tau\min(H+aI,0)\ \le\ \mathcal C+10^{-6}\mathcal R_p,\qquad
 \mathcal R_p=\sum p_{ij}\tau\big[((K-4I)/8)^i R (T/4)^j R\big].
$$
Indeed bipartiteness replaces the negative part with $(\sqrt{4+K}-a)_+/2$. The polynomial $p$ is exactly the eight-step polynomial of that source, so $2i+4j+8\le16$. At $L>16$ there is no winding in $\mathcal R_p$. At $L=16$ any such winding would need sixteen successive unit steps along the same directed axis. Each of the two factors $R$ has zero straight length-four term because this term in $H^4$ cancels against $T$. Thus $\mathcal R_p$ still equals the lift value. The long-return bound just above (3) and the sum of squares (4) in the eight-step proof yield
$$
 \bar S-\mathcal C_\infty-10^{-6}\mathcal R_p\ \ge\ .0011d. \tag{1}
$$
This uses the upper comparison functional, before discarding the scalar-majorant slack. The lift has periodic bonds even with arbitrary twists.

For uniform reference $U$ as above one has $R=0$ by the local four-step identity. Its $H$ spectrum is separated by $\pm a$ into the requisite bands. In detail $K^2=D\in[8,16]$, and $\tau(KD^{-1/2})=0$ by displacement since $K$ has no entry at displacement in $4\mathbb Z^2$. Thus exactly half the $K$ eigenvalues are positive. Bipartiteness gives one quarter of the $H$ eigenvalues below $-a$, and the majorant is exact there and on the complementary spectrum. Consequently $E(U)/L^2=-a/4-\mathcal C(U)$. At arbitrary filling configuration the variational principle gives $E(H)/L^2\ge-a/4-\mathcal C-10^{-6}\mathcal R_p$. It remains to bound the difference in winding contributions
$$
 W=(\mathcal C-\mathcal C_\infty)-(\mathcal C(U)-\bar S).
$$

## 2. A finite-size linear term

Set $C=\langle\cos\Phi\rangle$. Then
$$
 |C|\le F_m d,\qquad F_4=14.1,\quad F_m=m^2\quad(m\ge5). \tag{2}
$$
In fact $C^2\le G$ and $C^2\le h/2$ by averaging adjacent cosines. For $m\ge5$, when $d\ge1/(4L^2)$ this gives $|C|\le\sqrt{d/3}\le2Ld/\sqrt3\le L^2d/16$. Otherwise every $|\cos\Phi|<1/2$ and every pair penalty is below $1/2$. All faces are within $\pi/6$ of one common sign of $\pi/2$, since opposite signs would give penalty at least $3/2$. Write $\delta_f$ for the deviations. The product of the face phases is one, so $L^2\bar\delta\in2\pi\mathbb Z$. The elementary bound $|u|\le(\pi/3)|\sin u|$ on this interval, also applied to pair means, gives
$$
 \bar\delta^2\le(\pi/3)^2\min(G,h/2)\le\pi^2d/27 .
$$
Thus $|\bar\delta|\le L^2\bar\delta^2/(2\pi)$ even when it vanishes. The error between the sine and its argument averages at most $(\pi/36)(\pi/3)^2G<.1G$. This proves (2) since $\pi/54+.1/20^2<1/16$.

For $m=4$, the bound $|C|\le\sqrt{d/3}$ suffices when $d\ge 1/(3\cdot14.1^2)$. Otherwise $d<1/596$ and each squared cosine is below $256/596$. All deviations lie within $.73$ of a common quarter orientation. Indeed $\sin(.73)\ge .73-.73^3/6>\sqrt{256/596}$ and an opposite-sign pair would cost at least $1+\cos(1.46)>1>512d$. On this interval $|u-\sin u|\le .15\sin^2u$ by $|u|^3/6$ and $\sin u/u\ge1-.73^2/6$. Thus $|\bar\delta|\le\sqrt{d/3}+.15d\le(.578+.15\cdot.041)\sqrt d$. Quantization as above gives $|C|\le[128(.578+.15\cdot.041)^2/3.14+.15]d<14.1d$.

## 3. The cost of a winding word

Write $F_n$ for the coefficient of $x^n$ in $F(12+x)$ for $F=S,c,b$. All expansions converge absolutely since $\|T\|\le4$. A coarse word of length $n$ is any ordered sequence of $n$ cardinal steps of length four. Only words with net coarse displacement $m(u,v)\ne(0,0)$ contribute to $W$. Indeed the only $4\mathbb Z^2$ displacement in $R$ is zero, $K$ has none, and $K^3$ has only zero and the four unit coarse displacements. In the latter case take the transport of $K^3$ as the **last** coarse step of the word and divide that matrix entry by its straight transport to get a factor $B_e$. Hence the face-dependent multiplier of the path product $Z$ is
$$
 M=c_n R_{xx}+b_n (K^3)_{xx}+b_{n-1}B_e .
$$
Here $x$ is the initial site and $e$ the last oriented edge. Use averages over translations and rotations of each word. On the uniform field $M=0$ and $Z=\zeta=\xi^{u+v}$ for every word, since the coarse plaquettes have trivial holonomy.

The short-walk identities in the cited [strip estimate, §2](https://github.com/wildfew/square-lattice-flux/blob/49819e9a358c808b685ae2ab2a181737b80f5c7f/research/global-sos.md) give $R_{xx}$ as twice the sum of the four incident face cosines. The $K^3$ diagonal consists of eight times that same sum, plus twice the sum of the eight exterior neighbors across their outward edges, plus a nonnegative term of mean $24h$. The incident faces split into adjacent pairs and so do the eight exterior neighbors.

**Sharper marked-edge bound.** On one side write $z_1,\ldots,z_4$ for the four face phases along the edge and $w_j=z_jz_{j+1}$. For the other side conjugate all four phases. Up to exchanging these conventions, $B_e$ is the sum over the two sides of the following expression (the constant two plus every nonempty consecutive product):
$$
 -\bar z_2-\bar z_3+(1+w_2)
 +(1+w_1)(1+w_3)
 +[(z_1+\bar z_2)+(z_4+\bar z_3)](1+w_2).
$$
This follows by expansion since $w_2(\bar z_2+\bar z_3)=z_2+z_3$. Each of the last two product terms has mean absolute value at most $2h$ and $4h$, respectively, by Cauchy–Schwarz since each factor $1+w$ or $z_j+\bar z_{j+1}$ has squared RMS $2h$. The real part of $1+w_2$ costs $h$ per side. The imaginary contributions of $-\bar z_2-\bar z_3$ across the two sides are two differences of sines on adjacent faces. For angles $A,B$ with $H=1+\cos(A+B)$,
$$
 |\sin A-\sin B|\le H+\sqrt{2H}(|\cos A|+|\cos B|)/2 .
$$
Indeed with $t=(A+B)/2$, $u=(A-B)/2$, use $|\sin u|\le|\sin u\sin t|+|\cos t|$ and the cosine difference formula. Each difference therefore costs at most $h+\sqrt{2hG}$ in mean absolute value. Altogether the marked terms discarded here cost at most $16h+2\sqrt{2hG}\le18d$.

The retained real part of $B_e$ is minus four cosines grouped in adjacent pairs. The retained imaginary part is the difference of two imaginary parts of $w_2$, with RMS at most $2\sqrt{2h}$. Each adjacent-pair cosine average has mean $C$ and squared RMS at most $\min(G,h/2)\le d/3$ by the cosine sum formula. These bounds use the simultaneous rotation average over both axes.

Set
$$
 H_n=4|2c_n+8b_n|+16|b_n|+4|b_{n-1}|,\quad
 X_n=F_m H_n+24|b_n|+18|b_{n-1}|,\qquad
 Y_n^2=2(H_n^2/3+8|b_{n-1}|^2).
$$
Put $P=\langle|Z-\zeta|^2\rangle/2$ for this averaged word. On the retained multiplier split $Z=\zeta+(Z-\zeta)$. The first term uses the mean real part, bounded by $H_n|C|$. The retained multiplier's squared RMS is at most $Y_n^2d/2$ by the preceding adjacent-pair estimates. By (2) and Cauchy–Schwarz, adding the discarded terms back with $|Z|=1$ gives
$$
 |\operatorname{Re}\langle ZM\rangle|\le X_n d+Y_n\sqrt{dP}.
$$
Write $Q_n=|S_n|$. For $n\ge1$, $S_n=(-1)^{n-1}Q_n$ as shown below. Since $n\equiv m(u+v)\pmod2$, the real contribution of $S_n(Z-\zeta)$ is **negative** $-Q_nP$ for odd $u+v$ and $+Q_nP$ for even $u+v$. In both cases charge the mixed term by
$$
 Y_n\sqrt{dP}\le\tfrac{15}{16}Q_nP+\frac{4Y_n^2}{15Q_n}d.
$$
Keep the leftover negative $-Q_nP/16$ for the four straight words of length $m$ and drop it for other odd words. Let $J$ be the average of $|Z-\xi|^2/2$ on these straight cycles, including all roots. The retained contribution is $-Q_m J/4$.

For even winding we have the elementary bound
$$
 P\le 2(n/m)^2J+2n^4d .
$$
Move all horizontal steps before all vertical steps, or vice versa, using whichever order takes fewer swaps. Each mixed pair contributes one swap to exactly one of the two orders, so the smaller count is at most $n^2/8$. Let $\delta=\langle1-\cos(\Phi_1+\Phi_2+\Phi_3+\Phi_4)\rangle$ over four consecutive faces in a straight strip, averaging translations and both axes. With $A=\Phi_1+\Phi_2$ and $B=\Phi_3+\Phi_4$, the squared triangle inequality applied to $e^{iA}+1$ and $e^{-iB}+1$ gives $1-\cos(A+B)\le 2[(1+\cos A)+(1+\cos B)]$. Consequently $\delta\le4h$. A swap contributes a coarse plaquette. Its normalized RMS distance from one (RMS divided by $\sqrt2$) is at most $4\sqrt{\delta}\le8\sqrt d$ by splitting the square into four parallel strips of four faces. Rotating the words averages over both strip directions. The sorted word after cancellations consists of $|u|+|v|\le n/m$ straight cycles. Apply the triangle inequality in normalized RMS, then square. Thus each even winding word costs at most $2Q_n P$ in addition to the common defect cost above.

## 4. Two numerical inequalities

Let $O_n,E_n$ count the odd and even winding words, excluding zero winding. A cardinal step becomes a pair of independent signs in the coordinates $(x+y,x-y)$. Define $p_n(k)=\binom n{(n+k)/2}$ with out-of-range and nonintegral entries zero. Then
$$
 O_n=\left(\sum_{j\ {\rm odd}} p_n(jm)\right)^2,\qquad
 E_n=\left(\sum_{j\ {\rm even}}p_n(jm)\right)^2-p_n(0)^2 .
$$
These count all words before averaging. Rotation is a bijection preserving the classes. Thus
$$
 W\le A_m d+(B_m-Q_m/4)J,
$$
$$
 A_m=\sum_{n\ge m}\left[(O_n+E_n)\left(X_n+\frac{4Y_n^2}{15Q_n}\right)+4n^4 E_n Q_n\right],
 \qquad B_m=\sum_{n\ge m}4(n/m)^2 E_n Q_n .
$$
The integer [checker](check.py) yields $A_m\le .001061364$ and $B_m/Q_m\le .101368$ for every stated $m$. Together with (1) this proves
$$
 \frac{E(H)-E(U)}{L^2}\ge .000038636d+.148632 Q_m J.
$$
For equality, $d=0$ forces uniform quarter flux of a single sign and $J=0$ forces both twists. Conversely the resulting fields are gauge equivalent up to complex conjugation, by factoring every closed walk into plaquettes and the two straight cycles.

## 5. Reproducing the inequalities

Run **python -I -B check.py** in this directory with Python 3.12. The code uses only integers. Write $t=\sqrt{12}$, $s=\sqrt{4+t}$, $f(x)=1-\sqrt{1-x}$ and
$$
 q(x)=S(12)-S(12-12x)=\frac{s}{4}f\left(\frac{t}{s^2}f(x)\right).
$$
All positive-order coefficients are positive. In particular $q_n=12^nQ_n\ge1/(32n^2)$ since $f_n\ge1/(2n^2)$ by its first-order recurrence. The relations used are
$$
 8s q=t f+16q^2,\quad c(12-12x)=q'(x)/12,\quad
 b(12-12x)=\frac{(1-x)q'(x)-S(12)/2+q(x)/2}{12t}(1-x)^{-3/2}.
$$
The checker encloses all coefficients with integer lower and upper bounds scaled by $10^{35}$ using floor and ceiling division. The dependence of $b$ on $a$ is affine, so the two endpoint intervals suffice. For $4\le n\le480$ the code checks that the coefficient of $x^n$ in $b(12-12x)$ is at most minus one quarter of that in $c(12-12x)$. This allows $4|2c_n+8b_n|+16|b_n|=48|b_n|-8|c_n|$, using the lower enclosure of $|c_n|$ in the subtraction. For example the factor $12$ multiplying the bound for $b_{n-1}$ converts the previous coefficient to current scale. Sum upper bounds at scale $10^{175}$ through $n=480$.

On $|z-12|=11$, the principal roots have positive real parts, $|\sqrt z|\ge1$, $2\le|\sqrt{4+\sqrt z}|<3$, so $|S|,|b|,|c|<2$. By Cauchy each coefficient is bounded by $2/11^n$. Consequently $Y_n\le684/11^n$, $X_n\le3000 n^2/11^n$. Using the lower bound on $Q_n$ and $O_n+E_n\le4^n$, both omitted summands are bounded by $10^8 n^4(2/5)^n$. From $481$ the successive ratio is below $1/2$, so twice the first bound suffices.

The finite arithmetic checks only the new winding estimates. The analytic comparison and the cited plane proof ingredients remain necessary for the conclusion.
