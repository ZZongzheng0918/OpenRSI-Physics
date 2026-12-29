# Exact third-order decoupling cost for arbitrary single-qubit frames

**Theorem.** Under the assumptions of [PC-91295](https://openrsi.foundation/openrsi-physics/commons/p/PC-091295/) the minimum number of positive free-evolution intervals is **14**, even for arbitrary instantaneous single-qubit unitaries. Equivalently at least 13 changes of frame are necessary.

The 14-interval solution is due to Huai-Ming Yu in [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/11416). We prove the matching lower bound. We use three steps. A quaternion covariance forces a short sequence to have a preferred input direction. A signed-area obstruction forces the image of that direction to remain on one line. Finally, a count of closed excursions excludes every remaining short schedule. The [Pauli calculation](pauli.md) motivated the proof but is not needed for it.

## 1. Exact consequences of order three

Normalize total time to one. Identify imaginary quaternions with real three-vectors, using $e_i=-i\sigma_i$ so that $ab=-a\cdot b+a\times b$ on vectors. Write $q(t)$ for a unit quaternion representing the conjugation by the adjoint frame. Thus the three imaginary columns are $R_i=q e_i\bar q$ and form a proper rotation. Put $R_0=1$ (the real quaternion), $F_i(t)=\int_0^t R_i(s)\,ds$ for $i=1,2,3$. The sign of $q$ on each interval is immaterial.

First project the Dyson expansion onto traceless qubit matrices. This removes the entire bath-only term, so no regularity assumption on $V(T)$ is needed. Every ordered integral of a product of up to three letters $R_a$, including identity letters, is real. Indeed each free bath word in the Dyson expansion must have scalar qubit coefficient. To isolate any word of length $d$ use a bath with $d+1$ vertices on a path, choosing each Hermitian bath operator to be the symmetric adjacency of the edges bearing its label. At order $d$ the two endpoints communicate by just one walk. The factors of $i$ in the Pauli convention are fixed complex scalars for that word. Taking conjugates allows either ordering convention. This argument also works after any common oriented change of the three input axes by multilinearity.

Use bare integrals for integration from zero to one. Placing up to two identity letters first gives

$$
\int t^k R_i=0\quad(0\le k\le2),\qquad
F_i(1)=0,\qquad \int F_i=\int t F_i=0.
$$

For any $a\in\mathbb H$ write $A=q a\bar q$, a real linear combination of the four letters. Each of
$$
\int t^k A\ (k\le2),\quad
\int t^k F_i A,\quad \int t^k A F_j\ (k=0,1),\quad
\int F_i A F_j
\tag{1}
$$
is real. For the last integral write $F_j(t)=-\int_t^1 R_j$ on the right. For $\int t F_i A$ write $t=1-(1-t)$ and append an identity letter for the second contribution. For $\int t A F_j$ use the future representation and prepend an identity. In particular $\int F_i F_j$ is real.

## 2. A rank deficit implies a preferred direction

Stack four quaternion blocks as a real column of length 16,
$$
W_0=q,\qquad W_i=F_i q-t q e_i\quad(1\le i\le3).
$$
They are constant on each interval since $R_i q=q e_i$. The real matrix $G=\int W W^T$ has rank at most the number of intervals. By (1)
$$
\int W_i a\overline{W_j}\in\mathbb R
\qquad(0\le i,j\le3,\ a\in\mathbb H).
\tag{2}
$$
For instance for $i,j>0$ the integrand expands into $-F_i A F_j+tF_i q(a e_j)\bar q+tq(e_i a)\bar q F_j-t^2q(e_i a e_j)\bar q$. Terms with index zero use the same identities.

Equation (2) implies $G$ is invariant under simultaneous left multiplication of all blocks by any unit quaternion $h$. Indeed this multiplication conjugates the real integrals in (2) by $h$ and hence fixes them. The map $a\mapsto \int W_i a\overline{W_j}$ uniquely determines the real $4\times4$ block $G_{ij}$ since the 16 maps $a\mapsto e_b a\bar e_c$ ($e_0=1$) are mutually orthogonal for the real Hilbert–Schmidt product with squared norms four. This follows by applying them to the four basis units, also checked by the script.

Assume $N\le13$. A nonzero real kernel element $c=(c_i)$ therefore gives kernel elements $(h c_i)$ for all $h$. Their inner products with $W$ vanish on every interval of positive duration. In detail, $0=(hc)^T G(hc)$ is a sum of positive durations times squares of $\Re((\sum_i W_i\bar c_i)\bar h)$. Taking the four basis values of $h$ shows
$$
 \sum_{i=0}^3 W_i b_i=0,\qquad b_i=\bar c_i .
$$
The first interval gives $b_0=0$. On the last, $F_i=(t-1)R_i$ so $\sum_{i=1}^3 e_i b_i=0$. Thus $\sum_{i=1}^3 F_i q b_i=0$ everywhere inside the intervals.

There must be a change of frame by the first moment. Rotate the three input axes and the bath coefficients together, choosing the first axis along the imaginary part of the first relative quaternion. Thus choose the oriented input basis so that $\bar q_-q_+=\cos\theta+e_1\sin\theta$ at the first change, with $\sin\theta\ne0$. One can make this choice before the rank argument. Evaluating the last relation just after this change and dividing out the first length and left factor $q_-$ gives $\sum_i e_i(\cos\theta+e_1\sin\theta)b_i=0$. Since $e_i e_1=-e_1 e_i-2\delta_{i1}$, it follows that $b_1=0$, $b_3=-e_1 b_2$ and $b_2\ne0$. Right cancellation gives
$$
 F_2=F_3 R_1,\qquad F_3=R_1\times F_2,\qquad F_2\perp R_1 .
\tag{3}
$$
Indeed the scalar part of the first identity implies orthogonality. In particular where $F_2\ne0$, $R_1=(F_2\times F_3)/|F_2|^2$. By continuity of the primitives, changes of $R_1$ can occur only when $F_2=F_3=0$.

On each maximal constant-$R_1$ block, $F_2$ starts and ends at zero and has unit speed. Thus every block uses at least two intervals. There are at most six blocks.

## 3. A six-edge lemma

**Lemma.** A piecewise constant vector $n$ on at most six intervals with primitive $P(t)=\int_0^t n$ lies on a single line through zero provided
$$
 P(1)=0,\quad \int P=\int tP=0,\quad
 \int P\times n=\int tP\times n=0,\quad
 \int |P|^2 n=0 .
\tag{4}
$$
These hold for $n=R_1$ by Section 1. For the last identity, $P n P=|P|^2 n-2(P\cdot n)P$ is imaginary and its integral real. Adding the integral of $(|P|^2 P)'$ gives the claim.

**Proof.** Subdivide to six positive lengths $l_0,\ldots,l_5$. Put $s_0=0$, $s_{i+1}=s_i+l_i$. Index the five internal vertices by $p_i=P(s_{i+1})$ for $0\le i\le4$. For each Cartesian coordinate the column of its five values lies in
$$
 E=\ker\begin{pmatrix}w\\ v\end{pmatrix},\quad
 w_i=l_i+l_{i+1},\quad v_i=w_i(s_i+s_{i+1}+s_{i+2}).
$$
This follows by integrating the linear hat functions against 1 and $t$. The ratios $v_i/w_i$ strictly increase, so $\dim E=3$.

Take any two coordinate columns $x,y$ and denote their minors by $p_{ij}=x_i y_j-y_i x_j$. Write $a_i=p_{i,i+1}$ and $d_i=s_{i+1}+s_{i+2}$ for $0\le i<4$. The area identities give
$$
 B=\sum a_i=0,\qquad C=\sum d_i a_i=0.
$$
Both are linear forms on $\bigwedge^2 E$, as are $a_0$ and
$$
 D=\det\left[\,1,\ d_i,\ x_i+x_{i+1},\ y_i+y_{i+1}\,\right]_{i=0}^3.
$$

We need two facts about the lengths. The triples $(B,C,D)$ and $(B,C,a_0)$ each consist of independent forms on $\bigwedge^2 E$. Here is the entire finite certificate. Evaluate each form in the three columns $k=0,2,4$ by substituting
$$
 p_{ij}^{[k]}=\det\begin{bmatrix}w\\v\\e_k^T\\e_i^T\\e_j^T\end{bmatrix}
$$
where these $e_i$ are the five standard coordinate vectors. These minors describe bivectors on $E$ by contraction with $w,v$ (both contractions vanish by repeated rows). For $D$, expand in its last two columns using row pairs $i<j$, summing
$$
 (-1)^{i+j+1}(d_b-d_a)
 (p_{ij}+p_{i+1,j}+p_{i,j+1}+p_{i+1,j+1})
$$
where $a<b$ are the remaining rows. With the forms as rows the two $3\times3$ determinants expand as follows.

| Forms | Degree | Nonzero coefficients | Minimum | Maximum | Sum |
|---|---:|---:|---:|---:|---:|
| $B,C,D$ | 11 | 1800 | 1 | 8664 | 1036800 |
| $B,C,a_0$ | 10 | 1017 | 1 | 865 | 69120 |

[verify.py](verify.py) performs this expansion using integer arithmetic on six-variable polynomials. Both determinants are strictly positive on the open positive orthant. Independence follows because a linear dependence among forms would annihilate every evaluation matrix, regardless of the choice of test bivectors. The [alternative proof](alternate.md) provides a different certificate.

Since $B$ is nonzero as a form, the coordinate columns cannot span all of $E$ (otherwise $B$ vanishes on a basis of bivectors). Suppose they span a plane. Use orthonormal coordinates in that physical plane to obtain independent $x,y$. Then $a_0\ne0$ and $D\ne0$ by the two independence tests. But in two dimensions $\int |P|^2 n=0$ and $\int (P\cdot n)P=0$ imply $\int\det(P,n)P=0$ by a quarter turn. On each internal edge $\det(P,n)$ is constant with integral $a_i$. The two outer edges have zero determinant. Hence
$$
 \sum_{i=0}^3 a_i(1,d_i,x_i+x_{i+1},y_i+y_{i+1})=0 .
$$
This contradicts $D\ne0$. The lemma follows.

## 4. Two families of closed excursions

Now $R_1=h e$ for a fixed unit vector $e$ and $h=\pm1$. Put $X=\int_0^t h$. On the plane perpendicular to $e$ let $J$ be the quarter turn $e\times$. Let $U=(F_2-J F_3)/2$ and $V=(F_2+J F_3)/2$. By (3) on plus blocks $U=F_2,V=0$ and on minus blocks $V=F_2,U=0$. The active primitive is a closed polygonal excursion with unit slopes. Consecutive slopes within a block differ since two columns determine the rotation.

In each family write $W$ for its active primitive extended by zero and $a(t)$ for accumulated time in this family, $b=t-a$. These clocks are $(t\pm X)/2$ in some order. We have
$$
 \int W=\int aW=\int bW=0,\qquad \int |U|^2=\int |V|^2.
\tag{5}
$$
Indeed $\int X F_j=0$ for $j=2,3$ by the vector part of $\int F_1 F_j$ and orthogonality to $e$. The energy equality follows from $\int F_2 R_1 F_2=0$, using (3). Each family has duration $1/2$, time centroid $1/2$ and normalized time variance $1/12$. At least four blocks are required since $h$ annihilates every quadratic (otherwise the polynomial with simple roots at all switches has one sign after multiplication by $h$).

**Two blocks in a family.** Their vector areas $\int W$ must separately vanish because $b$ is constant with distinct values on them. Each needs at least three intervals. At three intervals the two interior vertices must be collinear with the origin, since their positive hat weights give zero sum. Hence slopes alternate along a line and durations are $L/4,L/2,L/4$ for block length $L$. The first time moment has norm $L^3/32$ and energy $L^3/48$. If both have three intervals, $\int tW=0$ forces equal lengths.

**Three two-interval blocks in a family.** They are tents of lengths $A,B,C$, each of length $L$ having vector area of norm $L^2/4$ and energy $L^3/12$. Their vector areas annihilate constants and the three distinct active-time midpoints, so lie along a common direction with alternating signs. This gives $B^2=A^2+C^2$ and $A^2(A+B)=C^2(B+C)$, hence $A=C$, $B=\sqrt2 A$. Since the areas annihilate $b$, the intervening blocks have equal lengths.

## 5. Counting intervals

Call the starting family H and the other K.

* **Four blocks.** Each family has two blocks. One family costs at most six intervals and must have equal block lengths. But the switch times $x<y<z$ satisfy $x^m-y^m+z^m=1/2$ for $m=1,2,3$. The first two give $x+z=y+1/2$, $xz=y/2-1/8$ and the third gives $y=1/2$. Thus $x,z=(2\mp\sqrt2)/4$ and neither family has equal block lengths.
* **Six blocks.** One family consists of three tents. Reverse time if needed to place it first. Reversal preserves (5) since the reversed clocks are constants minus the old clocks. Write the H lengths $A,B,A$ and first two K lengths $q,q$. The first time moment of H equals $1/8+q(B+2A)=1/8+q/2$ and must equal $1/4$. This leaves zero time for the last K block.
* **Five blocks.** H has three blocks and K two. If H costs six, its tents force equal K lengths. Otherwise K costs at most six and again has equal lengths. Thus K lengths are $1/4,1/4$. Their time centroid makes H lengths $L,M,L$ with $2L+M=1/2$. Their variance gives
$$
 1/192+(3/8-L)^2=1/12,\qquad L=(3-\sqrt5)/8,\quad M=(\sqrt5-1)/4 .
$$
Since $M>2L$, H cannot be three tents. K costs six intervals and H seven. The three H vector areas have ratio $1:-2:1$ from the equally spaced inactive clock. If the middle were a tent, at least one end would be a tent as well, requiring $M^2=2L^2$. Thus both ends are tents and the middle has three intervals. All other blocks are collinear excursions individually. The signed area $\int F_2\times R_2=0$ forces the only possible triangular excursion, in the middle block, to have zero signed area too. Thus this triangle lies on a line. Its extrema have absolute heights $p,q$ summing to $M/2$, giving energy $2(p^3+q^3)/3\ge M^3/48$. The total H energy exceeds the K energy since
$$
 2L^3/12+M^3/48-2(1/4)^3/48=(9-4\sqrt5)/512=L^3/8>0 ,
$$
contradicting (5).

All possibilities with $N\le13$ have been excluded. The upper bound is checked for all 84 words in [verify.py](verify.py) over the exact radical field. No discretization, compactness gap at zero interval length or numerical minimization enters the argument.
