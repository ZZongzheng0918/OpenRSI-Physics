# PC-91370 · Optimal uniform twists and explicit local wells at sides 8 and 12

This argument for [the two outstanding sizes](problem.json) is independent of the large-size estimate. It proves **strict local** optimality modulo gauge, including both twists and all spatially nonuniform perturbations. Its uniform-field calculation uses the same four-step identity as in [the cited plane argument](proof.md). Here are details for the small tori.

## Uniform twists

Set $V=L^2$, $m=L/4$, and choose the horizontal and vertical hoppings $e^{i\alpha/L}$ and $i^xe^{i\beta/L}$. Every field with constant plaquette product $i$ is gauge equivalent to one of these. Indeed choose $\alpha,\beta$ to reproduce the two straight cycle products, divide by the chosen field and integrate the remaining flat link phases from a root. Products are path independent because the elementary faces and two cycles generate all loops up to commutators.

For nearest-neighbor hopping $H$ and $K=H^2-4I$ we have
$$
 K^2=12I+T
$$
with $T$ the four straight length-four shifts including phases. To check this, the horizontal and vertical unit shifts $A,B$ obey $AB=iBA$. The pure four-step displacements of $H^4$ are the four stated terms. The terms with net displacement $(3,1)$ or $(2,2)$ and their images cancel by the sums of fourth-root phases. The pure axial length-two coefficient of $H^4$ equals $8$ times that of $H^2$ (four pure-axis words and the sum $4$ from two perpendicular steps of opposite sign). For displacement $(1,1)$, grouping according to which axis contributes three steps gives $4(1+i)$ from each group up to the common transport convention. The zero displacement has coefficient $28$, since the eight oriented elementary circuits contribute zero in total. These coefficient comparisons take place before identifying shifts on the torus.

On each residue class modulo four the coarse shifts diagonalize with eigenvalue sum $t_j+u_k$, where
$$
 t_j=2\cos((\alpha+2\pi j)/m),\quad
 u_k=2\cos((\beta+2\pi k)/m),\qquad 0\le j,k<m.
$$
On each eigenspace of $K^2$ the trace of $K$ is zero. Indeed the corresponding projection is a polynomial in $K^2$, while $K$ has no entries connecting sites of equal residues in both directions. Thus $\pm\sqrt D$ have equal multiplicity for $K$ there, with $D=12+t_j+u_k$. Bipartiteness then gives
$$
 E=-4\sum_{j,k}\sqrt{4+\sqrt{12+t_j+u_k}} .
$$
Multiplicity is counted before combining repeated $D$. The occupied levels lie below every other level since $8\le D\le16$.

At fixed $k$, $t_j$ are roots of the monic Chebyshev polynomial $2T_m(t/2)-b$, $b=2\cos\alpha$. In the interior $-2<b<2$ the derivative of $\sum_j s(12+t_j+u_k)$ with $s(D)=\sqrt{4+\sqrt D}$ is the divided difference of $s'(12+t+u_k)$ on the $m$ roots, by implicit differentiation. Its sign is $(-1)^{m-1}$ because $s''<0$ and $s'''>0$ for $D>0$ (differentiate $s'=1/(4s\sqrt D)$). This covers $m=2,3$. Continuity includes repeated-root endpoints. Apply the same argument in the second coordinate. Hence the unique minimizing twists are $e^{i\alpha}=e^{i\beta}=(-1)^{m-1}$. For $L=8$ one gets $D=12$ only, at multiplicity $16$ for the occupied level. For $L=12$ the values $D=10,13,16$ give occupied multiplicities $16,16,4$, respectively.

## Certified Hessian

Use one real bond-angle coordinate per positively oriented edge. At these best uniform fields, translations and quarter turns of the lattice preserve the gauge class, including the two straight cycles. The gradient is constant by translation, hence zero by optimality among uniform twists. The Hessian commutes with translations. For an edge $e=(i,j)$ let $V_e$ have entries $i_{\rm imag} H_{ij}$ and the conjugate reverse entry there and zero elsewhere. Denote the spectral projections by $P_a$ for the distinct eigenvalues $a$, with $O$ the occupied eigenvalues. Put
$$
 G_a=\sum_{b\notin O}P_b/(b-a),\qquad
 M_{ef}=-\frac{E}{2V}\mathbf1_{e=f}-2\operatorname{Re}\sum_{a\in O}\operatorname{Tr}(P_a V_e G_a V_f).
$$
This is the Hessian of total energy. Differentiate the occupied projection $P$ using $P^2=P$ and $[H,P]=0$. Its derivative has only off-diagonal occupied-to-empty blocks and their adjoints, with denominator $a-b$. The direct second derivatives contribute the first term because each individual edge contribution to $\operatorname{Tr} PH$ is identical by symmetry and the second derivative negates that edge.

Each Fourier wave vector gives a Hermitian $2\times2$ Hessian block. At nonzero momentum one direction is a gauge gradient, so the other eigenvalue equals the trace. At zero momentum quarter-turn invariance forces the real symmetric block to be a scalar multiple of the identity. Thus the two same-axis kernels at the origin suffice. Their sum at displacement $x$, Fourier transformed by cosines, gives the trace. No assumption on the mixed kernels enters.

Run **python -I -B local.py** with python-flint 0.9.0. At 180 bits the [checker](local.py) constructs all spectral values from the displayed $D$ lists, counting the zero eigenvalue just once. It computes columns of $P_a=\prod_{b\ne a}(H-bI)/(a-b)$ at the origin and its two neighbors by powers of $H$. These suffice because
$$
 \operatorname{Tr}(P_a V_e G_a V_f)=
 \sum_{i,j,k,l}(P_a)_{li}(V_e)_{ij}\overline{(G_a)_{kj}}(V_f)_{kl}.
$$
The loop checks strict lower bounds on all Fourier blocks with ball arithmetic, including the factor one half at zero. The [output](local_results.txt) lists the minima, and the simultaneous lower bounds used here are

| $L$ | constant modes | nonconstant physical modes |
|---|---:|---:|
| 8 | .021 | .043 |
| 12 | .002 | .037 |

## Finite radius

Let $X$ be a unit vector in the real Euclidean bond-angle space, orthogonal to gradients. Write $H(t)$ for the perturbed hopping. For $|t|\le1/32$ the occupied gap is greater than $1.4$ because the initial gap exceeds $1.5$ and the operator change is at most $\sqrt2|t|$ (Frobenius bound). The initial gap follows also from the displayed levels, which lie on opposite sides of the radius-$1$ circle around $-11/4$ with radial margins exceeding $.75$. The projection is smooth, for example by the spectral contour integral. Both $\|H'\|_F,\|H''\|_F$ are at most $\sqrt2$. Thus $\|P'\|_F\le \sqrt2/1.4<1.02$. Differentiating $P^2=P$ twice bounds the block-diagonal part of $P''$ by $2\|P'\|_F^2$ in Frobenius norm. The remaining part solves the off-diagonal equation from
$$
 [H,P'']=-[H'',P]-2[H',P'].
$$
Its norm is bounded by $(\sqrt2+4\sqrt2\cdot1.02)/1.4$. Consequently $\|P''\|_F<8$. Differentiating $E'=\operatorname{Tr}PH'$ twice gives
$$
 |E'''|\le 8\sqrt2+2(1.02)\sqrt2+2<20 ,
$$
using $|\operatorname{Tr}PH'''|\le2\sum_e|X_e|^3\le2$. Taylor's inequality gives a strict excess of at least $t^2/6000$ whenever $0<|t|\le1/400$ at $L=8$ or $0<|t|\le1/4000$ at $L=12$. Orthogonal projection off gradients is an exact gauge change for bond-angle lifts. This proves the assertion in a neighborhood modulo gauge at either orientation. The argument leaves open configurations outside these neighborhoods.
