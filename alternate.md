# A second certificate for collinearity with at most six blocks

This argument verifies the geometric step for [PC-91295](https://openrsi.foundation/openrsi-physics/commons/p/PC-091295/). It uses the same moment identities as the main proof. The certificate below tests one degree-ten polynomial obtained from the kernels of two alternating forms. It does not require any minimum angle between consecutive edges.

## Statement and input identities

Let $F:[0,1]\to\mathbb R^3$ be continuous, affine on at most six successive intervals of positive duration, with $F(0)=F(1)=0$. Write $R=F'$ away from the breakpoints. Suppose
$$
\int_0^1 F\,dt=\int_0^1 tF\,dt=0,\qquad
\int_0^1 F\times R\,dt=\int_0^1 t(F\times R)\,dt=0,\qquad
\int_0^1 |F|^2R\,dt=0 .
\tag{1}
$$
Then $F$ takes values on one fixed line through zero.

In the application $F=F_1$ and $R=R_1$. The first two integrals follow by parts from the first and second time moments of $R$. The last integral also follows from the word with the same axis in all three positions. For imaginary quaternions, $F R F=|F|^2R-2(F\cdot R)F$. Integration of $(|F|^2F)'$ gives $\int F R F=2\int |F|^2R$. The first and third time slots of the ordered word supply $F$ and $-F$ since the path closes.

## Two forms on a three-dimensional space

Subdivide if necessary into exactly six intervals. Label lengths $L_0,\ldots,L_5>0$, times $t_0=0$, $t_{j+1}=t_j+L_j$ and interior vertices $P_i=F(t_{i+1})$ for $0\le i\le4$. Let $U$ be the subspace of $\mathbb R^5$ spanned by the three coordinate columns of these five vertices. Put
$$
H_i=L_i+L_{i+1},\qquad B_i=t_i+t_{i+1}+t_{i+2},\qquad G_i=H_i B_i .
$$
The scalar hat function at vertex $i$ has integral $H_i/2$ and first moment $G_i/6$. Consequently
$$
U\subset E=\{v\in\mathbb R^5:H\cdot v=G\cdot v=0\}.
$$
The space $E$ has dimension three because $H_i>0$ and the $B_i$ increase strictly.

For $0\le j\le3$ write $T_j=t_{j+1}+t_{j+2}$. Use coordinate covectors $e_i$ on $\mathbb R^5$ to define
$$
\Omega=\sum_{j=0}^3 e_j\wedge e_{j+1},\qquad
\Theta=\sum_{j=0}^3 T_j\,e_j\wedge e_{j+1}.
$$
The cross product $F\times R$ is constant on each open edge. Its integral along the edge from $P_j$ to $P_{j+1}$ is $P_j\times P_{j+1}$, and the time-weighted integral is $T_j/2$ times this vector. The initial and final edges contribute zero. Thus both alternating forms vanish on $U\times U$.

Identify covectors with vectors in the usual Euclidean coordinates and orient the coordinates by the displayed indices. Form the two vectors
$$
X=*(H\wedge G\wedge\Omega),\qquad
Y=*(H\wedge G\wedge\Theta).
$$
They lie in $E$. In an oriented orthonormal basis adapted to $\operatorname{span}(H,G)$ and $E$, wedging with $H\wedge G$ keeps only the components of each form on $E$ and multiplies them by the same nonzero area factor. In three dimensions the dual of an alternating two-form $\omega$ is the vector $a$ such that $\omega(v,w)=a\cdot(v\times w)$. Therefore, if $X,Y$ are independent, every two-plane in $E$ on which both forms vanish must contain both $X$ and $Y$. Also $U$ cannot be all of $E$ in this case.

## Certificate

Define
$$
C_j=X_jY_{j+1}-Y_jX_{j+1},\qquad
D=\sum_{j=0}^3 C_j(X_j+X_{j+1}).
\tag{2}
$$
Then $D<0$ for all positive lengths. Here are full expansion instructions. For each $i,j$ use $c_{ij}=0$ if $i=j$ or $i=j+1$. Otherwise let $r<s$ be the remaining two indices in $\{0,\ldots,4\}\setminus\{i,j,j+1\}$ and use
$$
c_{ij}=\operatorname{sgn}(i,j,j+1,r,s)\,H_r H_s(B_s-B_r),\qquad
X_i=\sum_j c_{ij},\qquad Y_i=\sum_j T_j c_{ij}.
$$
This is the coordinate expansion of the two duals above. Substitution in (2) and collection of equal monomials in $L_0,\ldots,L_5$ gives 1,515 nonzero terms of total degree ten, all coefficients between $-2252$ and $-1$. In particular the polynomial cannot vanish at positive lengths. The [standalone check](alternate.py) computes this expansion with integers, using six-tuples as exponent keys. Run `python -I -B alternate.py` from this directory. As an arithmetic check, at six unit lengths the vectors are $(60,-72,24,-72,60)$ and $(420,-552,144,-312,300)$ and $D=-207360$. The unnormalized lengths in this check are permissible by homogeneity.

## Contradiction from the cubic word

In particular $X,Y$ are independent since their dependence would give $D=0$. If $\dim U\ge2$, then $U=\operatorname{span}(X,Y)$ by the two alternating forms. The path therefore lies in a plane through the origin. Choose orthonormal coordinates $x,y$ on that plane. The last identity in (1) gives
$$
\oint x^2\,dy=\oint y^2\,dx=0,
$$
as the pure one-variable terms are exact differentials. Integrating $d(x^2y)$ and $d(xy^2)$ also yields $\oint xy\,dx=\oint xy\,dy=0$. Thus $\oint u^2\,dv=0$ for any two linear combinations $u,v$ of $x,y$. By the definition of $U$ we may take the combinations whose interior vertex values are precisely $X,Y$.

Linear interpolation on an edge with endpoints $(a,b)$ and $(c,d)$ gives
$$
3\int u^2\,dv=(d-b)(a^2+ac+c^2)=(ad-bc)(a+c)+c^2d-a^2b.
$$
The endpoint terms telescope over the closed path and the two exterior edges through zero have vanishing determinants. Consequently $3\oint u^2\,dv=D$, contradicting its strict negativity. Hence $\dim U\le1$, as claimed.
