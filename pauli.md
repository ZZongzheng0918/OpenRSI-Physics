# Preliminary lemma for Pauli frames

The subsequent [main proof](quaternion.md) covers arbitrary frames. This note records the initial restricted argument.

**Theorem.** In the model of [PC-91295](https://openrsi.foundation/openrsi-physics/commons/p/PC-091295/), suppose the cumulative control frames belong, up to phases, to a fixed Pauli quartet (arbitrary fixed left and right unitary factors are allowed). Third-order cancellation requires at least 14 intervals of positive duration. This is sharp within this class.

The upper bound comes from [proposal #11416](https://github.com/OpenRSI-Foundation/physics-commons/issues/11416). This special-case lower bound uses no grid on durations and no enumeration of words.

## 1. Word identities

Absorb fixed rotations by changing the bath coefficients and the qubit basis. Write $f_1,f_2,f_3$ for the toggling signs of $X,Y,Z$. Their product is one. Each sign triple is a color. Put $F_i(t)=\int_0^t f_i(s)\,ds$ on the normalized time interval $[0,1]$ and $V_i=\int_0^1 F_i^2$. Bare integrals below are over $[0,1]$.

Time-ordered bath words must vanish individually whenever the corresponding Pauli product is nonscalar. To isolate a word of length $d$, use a bath with vertices $0,\ldots,d$ and for each letter take the symmetric adjacency matrix of the edges of a path carrying that letter. The end-to-end entry at degree $d$ sees just one walk. This works also for repeated letters and letter 0, whose Pauli matrix is identity.

In a word listed here the earliest time comes first. Using a single $i$ preceded by zero, one or two identity letters gives

$$
 \int t^m f_i=0\quad(0\le m\le 2).
$$

In particular $F_i(1)=0$ and $\int F_i=\int t F_i=0$. Words $ij$ and $ij0$ for $i\ne j$ give $\int F_i f_j=\int t F_i f_j=0$. For $i=j$ these two integrals equal $0,-V_i/2$ by parts. Thus $\int F_i F_j=0$ for $i\ne j$, by integrating the derivative of $t F_iF_j$. Finally $iij$ gives $\int F_i^2 f_j=0$ for **all** $i,j$. For $i\ne j$ this also gives $\int f_i F_i F_j=0$ by parts, and likewise with $j$ in place of $i$.

## 2. A common covariance forces two primitives to agree in magnitude

For color $s=(s_1,s_2,s_3)$ its indicator is $(1+\sum_i s_i f_i)/4$. All colors therefore have duration $1/4$. Under normalized time on each color put

$$
 T=t-1/2,\qquad Y_i=s_iF_i,\qquad D_i=T-Y_i .
$$

These variables have mean zero. Their second moments are independent of the color. Indeed $\mathbb E_s T^2=1/12$, $\mathbb E_s TY_i=-V_i/2$, $\mathbb E_s Y_i^2=V_i$, and for distinct $i,j,k$,

$$
 \mathbb E_s Y_iY_j=s_i s_j s_k\int f_k F_iF_j=\int f_k F_iF_j .
$$

Each $D_i$ is constant on a visit to that color. If $N\le13$ some color has at most three visits, hence the common $3\times3$ covariance of $D$ has rank at most two. A nonzero real vector $c$ in its kernel gives

$$
 \sum_i c_i f_i F_i=(t-1/2)\sum_i c_i
$$

almost everywhere on **every** color. On the first interval the left side is $t\sum_i c_i$, so $\sum_i c_i=0$. Across the first change exactly two signs flip. Immediately after it, the displayed identity, by a one-sided limit, says that the two corresponding coefficients sum to zero. The third coefficient is zero. Relabeling axes, $f_2F_2=f_3F_3$ almost everywhere. Consequently $F_2^2=F_3^2$ everywhere by integration.

## 3. Reduction to alternating blocks

Write $h=f_1$, $X=F_1$, $U=(F_2+F_3)/2$, $V=(F_2-F_3)/2$. Then $UV=0$. On each maximal block with $h=+1$ the primitive $U$ has slopes $\pm1$ and $V$ is constant, necessarily zero. On a minus block the roles reverse. Both vanish at every block boundary. Each block costs at least two intervals. Since $h$ annihilates all quadratics it changes sign at least three times (otherwise use the polynomial with simple roots at its switches). Thus there are four, five or six blocks if $N\le13$.

For either group of blocks, call its active primitive $W$ and let $a(t)$ be time spent in this group up to $t$, $b(t)=t-a(t)$. These clocks are $(t\pm X)/2$ in some order. Section 1 gives

$$
 \int W=\int aW=\int bW=0,\qquad
 \int U^2=\int V^2.
$$

The energy equality follows from $\int h F_2^2=0$. Each group has length $1/2$, time centroid $1/2$ and normalized time variance $1/12$.

* **Two blocks in one group.** The two block areas $\int W$ vanish separately because the inactive clock $b$ takes two different constant values there. Each block costs at least three intervals. With exactly three the durations must be $L/4,L/2,L/4$ for block length $L$, since the primitive closes and has zero area. Its first time moment has absolute value $L^3/32$ and its energy is $L^3/48$. If both have three intervals, $\int tW=0$ forces equal lengths.
* **Three two-interval blocks in one group.** Each primitive is a signed tent of area $\pm L^2/4$, centered at its active-time midpoint, with energy $L^3/12$. The three signed areas annihilate constants and those midpoints. Hence the two outer signs agree and the middle sign is opposite. Writing the lengths as $A,B,C$ gives $B^2=A^2+C^2$ and $A^2(A+B)=C^2(B+C)$, hence $A=C$, $B=\sqrt2 A$. Since the areas also annihilate $b$, the two intervening blocks have equal lengths.

## 4. Elimination of all short schedules

Call the starting group H and the other K, exchanging the group names if needed.

**Four blocks.** Both groups have two blocks. One costs at most six intervals, so its two lengths are equal. But the switch times $x<y<z$ must satisfy $x^m-y^m+z^m=1/2$ for $m=1,2,3$. The first two give $x+z=y+1/2$ and $xz=y/2-1/8$. The third then forces $y=1/2$ and $x,z=(2\mp\sqrt2)/4$. Neither group has equal lengths.

**Six blocks.** One group uses three tents. Reverse time if needed to make it H (all the clock and moment identities are invariant under reversal). Write the H lengths $A,B,A$ and the first two K lengths $q,q$. The first time moment of H equals the active-clock integral $1/8$ plus $q(B+2A)=q/2$. It must equal $1/4$, forcing $q=1/4$ and leaving zero time for the final K block.

**Five blocks.** H has three blocks, K two. If H costs six intervals its tents force equal K lengths. Otherwise K costs at most six and has equal lengths by the two-block argument. So both K lengths are $1/4$. Their common time distribution is centered at $1/2$, so the H lengths are $L,M,L$ with $2L+M=1/2$. The K variance gives

$$
 1/192+(3/8-L)^2=1/12,\qquad
 L=(3-\sqrt5)/8,\quad M=(\sqrt5-1)/4 .
$$

Here $M>2L$, so H cannot consist of three tents. Thus K costs six and H costs seven. The three H areas have ratio $1:-2:1$ by the equally spaced inactive-clock values. If the middle block were a tent, at least one end would also be a tent, requiring $M^2=2L^2$. Thus the middle has three intervals and both ends are tents.

A closed three-interval primitive with unit slopes has energy at least $M^3/48$. Indeed its two extrema have absolute heights $p,q$ with $p+q=M/2$, and the energy is $2(p^3+q^3)/3$. The H energy therefore exceeds the K energy since

$$
 \frac{2L^3}{12}+\frac{M^3}{48}>\frac{2(1/4)^3}{48}.
$$

This contradicts the last identity in Section 3. All block counts are excluded. The exact 14-interval construction of the proposer's note attains the lower bound.

## Scope of this preliminary lemma

For arbitrary frames the three columns of a rotation replace the three signs. The conditional covariance in Section 2 uses the four indicator functions of the Pauli quartet. Sections 1–3 of [the general proof](quaternion.md) replace this argument using quaternion blocks and a geometric lemma.
