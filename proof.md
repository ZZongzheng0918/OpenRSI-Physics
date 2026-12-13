# Bounds for PC-90026 by explicit transitions and rational reconstruction

For Walter Lehn's [two IMEX-DIRK instances](https://github.com/OpenRSI-Foundation/physics-commons/issues/627), let $C^*(s,p)$ denote the unrestricted joint coefficient at $K=1/10$. I obtain

$$
\begin{aligned}
\frac{283670137956955972917686}{10^{24}} &\le C^*(4,3)\le \frac{4}{11},\\
\frac{200086605759316674323554}{10^{24}} &\le C^*(5,4)\le \frac{\eta}{11} < 0.431759.
\end{aligned}
$$

The endpoints on the left are exact rational numbers.
The number $\eta$ is the unique root in $(47/10,5)$ of
$81(x-4)^4=x(16-3x)^3$.
The upper bounds allow unequal weights, unequal abscissae on unused stages, repeated nodes and vanishing weights. They apply at any positive stiffness ratio upon replacing the factor $1/11$ by $K/(1+K)$. The lower certificates are specific to $K=1/10$.

## 1. Induced explicit transitions

Write $T=\tilde A$, $\beta=\tilde b$, $\alpha=K/(1+K)$,
$M=\alpha A+(1-\alpha)T$ and $w=\alpha b+(1-\alpha)\beta$.
Denote the augmented explicit and combined matrices by $S$ and $U$ respectively, with output row $*$ and zero output column. Fix any admissible $r>0$ and put $R=r/\alpha$.
Use the problem's $G=I+RU$, $P=rG^{-1}S$, $Q=(r/K)G^{-1}\tilde S$. Define
$$
B=P+Q=I-G^{-1},\qquad D=P/\alpha=R(I-B)S,\qquad v=\mathbf1-B\mathbf1.
$$
All three of $B,D,v$ are nonnegative. $B$ is lower triangular and substochastic. Its diagonal is strictly below one by invertibility of $I-B$. Thus $G=\sum_{n\ge0}B^n$, and both original augmented tableaux are nonnegative since $rS=GP$ and $(r/K)\tilde S=GQ$.

We may restrict to the output and the internal stages reachable from it along positive $B$ edges. Indeed $G_{*i}=R w_i$ for internal $i$, so this restricts to $w_i>0$. The retained rows cannot use any deleted stage in $G,P,Q,GP,GQ$, hence neither in the original tableaux. Deleting such stages preserves all conditions. Denote the remaining stage count by $m\le s$, in the original order. For each of $b,\beta$ the bushy trees give weighted mean square zero for $A\mathbf1-T\mathbf1$. Consequently all retained stages have common abscissae $c=A\mathbf1=T\mathbf1$. The first has $c_1=0$, so $T_{11}=0$ and $B_{11}=0$. At the output both weights sum to one. Write $h=R(c^T,1)^T$. Then
$$
t:=D\mathbf1=B\mathbf1\le\mathbf1,\qquad h=t+Bh.
$$
For clarity, $a=(c^T,1)^T=S\mathbf1=U\mathbf1$, so $D\mathbf1=R(I-B)a=B\mathbf1$ and $(I-B)h=t$. This proves the row-sum identity even when some weights vanish.

The matrix $D$ is strictly lower triangular and substochastic. Denote its internal block by $D_0$ and its output row restricted to internal stages by $d_*^T$. From $RS=GD$,
$$
RA=(I+RM)D_0,\qquad R b^T=d_*^T+R w^T D_0. \tag{1}
$$

**Visit bound.** Whenever $(w-b)^T D_0=0$, (1) implies
$R b^T=d_*^T(I-D_0)^{-1}$. This is the row of expected numbers of visits to internal stages starting at the output under $D$, with any row deficit terminating the walk. All transitions strictly decrease the index. Each stage is visited at most once, so
$$
R b_i\le1,\qquad R\le m. \tag{2}
$$

## 2. Four stages, order three

Equal weights give $R\le4$ by (2). Otherwise $u=b-\beta\ne0$ on the retained stages. The vectors $\mathbf1,c,Ac,Mc$ all lie in $\ker u^T$ by the order conditions through order three. The first three are independent. Indeed the first node is zero. At the first positive node $j$, $(Ac)_j=0$ by strict triangularity, while $b^TAc=1/6$. Thus $m=4$ and
$$
Mc=\delta c+z Ac .
$$
There is no constant term since the first row vanishes. Evaluating at $j$ gives $\delta=M_{jj}\ge0$. Multiplying by $b^T$ gives $1/6=\delta/2+z/6$, hence $z=1-3\delta$. The output requires a separate term since $w^Tc=b^Tc=1/2$. Put $a=h/R$ and let $e_*$ be the output unit vector. Then
$$
U a=\delta a+z S a+(\delta/2)e_* .
$$
Multiply by $R(I-B)$ and use $(I-B)e_*=e_*$, $(I-B)a=t/R$ and $R(I-B)U=B$. With $k=1/R+\delta$ this gives
$$
a=k t+z D a+(R\delta/2)e_*. \tag{3}
$$

Suppose $R>4$. We derive a contradiction in each of three cases.

### 2.1. Nonnegative $z$

For $0\le z\le1$, (3) and strict triangularity imply
$c_2\le k$, $c_3\le L=k(1+z)$ and $c_4\le H=k(1+z+z^2)$.
The fourth column of $D_0$ vanishes. Equation (1) therefore gives $Rb_4=D_{*,4}\le t_*\le1$ even for unequal weights. The first three summands below are nonpositive. For the fourth use $0\le c_4\le H$, $H\ge L$ and the convexity of $x(x-L)$ on $[0,H]$. Thus
$$
1/3-L/2=\sum b_i c_i(c_i-L)\le H(H-L)/R.
$$
Here $k<(7-4z)/12$, so
$$
\frac43 \le 2L+\frac4R H(H-L)
<2\frac{7-4z}{12}(1+z)+\left(\frac{7-4z}{12}\right)^2(1+z+z^2)z^2.
$$
This is impossible. The difference between $4/3$ and the rightmost expression multiplied by $144$ is
$$
f(z)=24-72z+47z^2+7z^3-9z^4+40z^5-16z^6>0.
$$
For an elementary certificate take the three subintervals $[l,h]$ below. The coefficients of $4^6(1+t)^6 f((l+ht)/(1+t))$ in ascending powers of $t$ are given by direct expansion, also checked in `algebra.py`.

| $[l,h]$ | Coefficients of degrees 0 through 6 |
|---|---|
| $[0,1/2]$ | 98304, 442368, 785408, 687616, 297216, 56320, 4352 |
| $[1/2,3/4]$ | 4352, 11008, 9984, 20032, 45488, 41856, 13056 |
| $[3/4,1]$ | 13056, 114816, 410288, 758592, 766464, 402432, 86016 |

Every coefficient is positive. The substitution covers $[l,h)$ for $t\ge0$, with the right endpoint covered by the leading coefficient.

### 2.2. $1/3<\delta\le2/3$

Now $z<0$ and (3) implies $0\le c_i\le k$. From $h=t+Bh$ at the output, $R\le t_*+Rkt_*$, or $t_*\ge1/(k+1/R)$. Since the output column of $D$ vanishes, $D_* a\le k t_*$ where $D_*$ denotes the full output row. Multiplication by $z$ reverses the inequality. Applying (3) and then $2-3\delta\ge0$ yields
$$
1\ge (2-3\delta) k t_*+ R\delta/2
\ge (2-3\delta)\frac{k}{k+1/R}+R\delta/2.
$$
But $k/(k+1/R)>1/2$ and $R>4$, so the last expression exceeds $1+\delta/2$.

### 2.3. $\delta>2/3$ via a finite triangular expansion

Only this case uses a marked explicit edge. In this subsection $t$ is a scalar expansion variable independent of the row-sum vector above. Let $W(q)=(I-qB)^{-1}$ and define the scalar
$$
J(q)=r^{-1}e_*^T W(q)P W(q)v .
$$
As $I-qB=G^{-1}[I-(q-1)RU]$, $P=rG^{-1}S$ and $v=G^{-1}\mathbf1$, we obtain
$$
J(q)=e_*^T[I-(q-1)RU]^{-1}S[I-(q-1)RU]^{-1}\mathbf1 .
$$
The coefficient of $(q-1)^d$ is $R^d\sum_{i=0}^{d} e_*^T U^i S U^{d-i}\mathbf1$. For $d=0,1,2$ each scalar summand is $1/(d+1)!$ by multilinearity of the colored tall chains. No commutation of $S$ and $U$ is needed. Thus, as a Taylor expansion at zero,
$$
J((1-t)^{-1})=1+Rt+(R^2/2+R)t^2+O(t^3). \tag{4}
$$

To express this same function as a finite convex combination, expand each $W$ by separating the diagonal of $B$. For $\Delta=\operatorname{diag}(B)$, $E=(I-q\Delta)^{-1}$,
$$
W=\sum_{n=0}^{4}[q E (B-\Delta)]^n E .
$$
Indeed the matrix in brackets is strictly lower triangular of size five. A nonzero term of $W P W$ follows a strictly decreasing sequence from the output through $\ell\ge1$ internal stages $I$. Exactly one edge is contributed by $P$ and the other $\ell-1$ by $q(B-\Delta)$. The left and right sequences share no vertex because $P$ is strictly lower triangular. Each visited stage contributes one diagonal factor $1/(1-qB_{ii})$. The output contributes one. Thus each scalar term in $J$ has the form
$$
C q^{\ell-1}\prod_{i\in I}(1-qB_{ii})^{-1},\qquad C\ge0.
$$
Here $C$ includes the terminal component of $v$ and the factor $1/r$. All denominators are positive at $q=1$. The values of these terms there sum to $J(1)=1$.

Discard zero terms, divide each term by its value at one, and put $q=(1-t)^{-1}$. The resulting normalized functions are
$$
(1-t)\prod_{i\in I}(1-x_i t)^{-1},\qquad
x_i=(1-B_{ii})^{-1}=1+RM_{ii}\ge1 .
$$
If stage one is present, $x_1=1$ cancels the numerator. Otherwise $I\subseteq\{2,3,4\}$ and for any chosen $i\in I$ use
$$
\frac{1-t}{1-x_i t}=\frac1{x_i}+\left(1-\frac1{x_i}\right)\frac1{1-x_i t}.
$$
Both coefficients are nonnegative and sum to one, including when $x_i=1$. We have expressed $J((1-t)^{-1})$ as a convex combination of products over subsets of **stage indices** $\{2,3,4\}$, even if scales coincide.

For each such product let $A_0$ be the sum of its selected scales and $B_0$ the sum of their squares (empty sums are zero). Its first two nonconstant coefficients are $A_0$ and $(A_0^2+B_0)/2$. Using $\mathbb E$ for this finite weighted average, (4) gives
$$
\mathbb E A_0=R,\qquad \mathbb E(A_0^2+B_0)=R^2+2R .
$$
First $B_0\ge A_0^2/3$ and $\mathbb E A_0^2\ge R^2$ imply $R^2+2R\ge4R^2/3$, hence $R\le6$. In particular $x_j/R=1/R+\delta>1/6+2/3>3/4$ at the first positive node $j$ from Section 2.

For every product we claim
$$
A_0^2+B_0-3RA_0+3R^2/2\ge0. \tag{5}
$$
If index $j$ is absent there are at most two scales. Then $B_0\ge A_0^2/2$ and the left side is at least $3(A_0-R)^2/2$. If present, set $x=x_j$, $y=A_0-x$ and use $B_0\ge x^2+y^2/2$. The resulting lower bound is
$$
\tfrac32(y+(2x-3R)/3)^2+x(4x/3-R)\ge0.
$$
Averaging (5) gives $R^2+2R\ge3R^2/2$, contradicting $R>4$. This completes the four-stage proof.

## 3. Five stages, order four

Let $V$ be the span of $\mathbf1,c,c^2,Ac$ (powers are componentwise). **It has dimension four.** Quadrature under $b$ has moments $1,1/2,1/3,1/4$. If $0$ and at most one other node were available, the ratios of successive positive-degree moments would agree. Thus the first three vectors are independent. Were $Ac$ quadratic in $c$, its constant term would vanish at stage one. Its other terms would be uniquely determined by
$b^TAc=1/6$ and $b^T(c\circ Ac)=1/8$, since the determinant of the two coefficient equations is $1/8-1/9=1/72$. The unique possibility is $Ac=c^2/2$. At the first positive node $j$, $(Ac)_j=0$, a contradiction.

Let $u=b-\beta$. The order conditions imply that
$$
u^T,\quad u^TA,\quad u^TM
$$
all annihilate $V$. For the last two rows the four tests are equality between the two root colors on the trees with internal tableau $X=A$ or $M$ and remaining factors $\mathbf1,c,c^2,Ac$. Their common targets are $1/2,1/6,1/12,1/24$. These follow by linearity from the original colored conditions. Since $m\le5$, the annihilator has dimension at most one. If $u\ne0$, both $u^TA$ and $u^TM$ are multiples of $u^T$. Nilpotence forces $u^TA=0$. The inverse of $I+RM$ preserves the same left eigenline. By (1),
$$
u^TD_0=R u^T(I+RM)^{-1}A=0.
$$
This also holds for $u=0$. Consequently (2) applies, since $w-b=-(1-\alpha)u$.

### Sharpening the visit bound by quadrature

We already have $R\le5$ and $b_i\le1/R$. It suffices to consider $R>47/10$, so all five stages are needed. Write $x=b_1$ and $y=R(1-x)$. Every weight is at least $1-4/R$, $R-1\le y\le4$ and $0<x<1/4$. Remove node one and normalize the other four weights to sum to one. Their raw moments of degrees one through three are $1/[2(1-x)],1/[3(1-x)],1/[4(1-x)]$. The variance and third centered moment are
$$
\sigma^2=\frac{1-4x}{12(1-x)^2},\qquad \mu_3=\frac{x^2}{4(1-x)^3}.
$$
Let $Z$ be the standardized random variable and $H=\max Z>0$. The variance is positive because $x\le1/R<1/4$. Each of the four conditional weights is at least $q=1-3/y$ because the other three sum to at most $3/y$. Here $0<q\le1/4$. If $p$ denotes the total mass at $H$, then $q\le p<1$ even for repeated nodes. The mean and second moment off this event give, by Cauchy–Schwarz,
$$
p^2H^2\le (1-p)(1-pH^2),\qquad H^2\le (1-p)/p\le(1-q)/q.
$$
Expanding $\mathbb E[(H-Z)(Z+1/H)^2]\ge0$ and using that $H-1/H$ increases with $H>0$ gives
$$
0<\mu_3/\sigma^3\le H-1/H\le (1-2q)/\sqrt{q(1-q)} .
$$
Both ends are positive. Squaring and substituting $x=1-y/R$ and $q=1-3/y$ gives
$$
\frac{108(R-y)^4}{R(4y-3R)^3} \le \frac{(6-y)^2}{3(y-3)}.
$$
The ratio of left to right decreases with $y$ at fixed $R$ on $[R-1,4]$. Its logarithmic derivative is
$$
-\frac4{R-y}-\frac{12}{4y-3R}+\frac{2}{6-y}+\frac1{y-3}<0,
$$
since $0<R-y\le1$, $4y-3R\ge R-4>0$, $6-y\ge2$ and $y-3>7/10$. In particular the derivative is less than $-4+1+10/7<0$. The ratio is therefore at most one at $y=4$ if it is at most one at the actual $y$. This reduces to
$$
81(R-4)^4\le R(16-3R)^3.
$$
The left side increases and the right side has derivative $(16-3R)^2(16-12R)<0$ on $[47/10,5]$. They cross exactly once there, at $\eta$, giving $R\le\eta$. Substitution of rational endpoints (see `algebra.py`) brackets $\eta$ strictly between $474934448892122/10^{14}$ and $474934448892123/10^{14}$.

## 4. Constructive zero-tolerance lower bounds

These are rational reconstructions from [Walter Lehn's numerical records](https://github.com/xallace/physics-commons-imex-ssp-rk/tree/37daa7e51535007ad556ba5e1660947dab0a32db/record). The reference four-stage construction in that package already certified $0.283670$. Our construction uses common nodes for both instances and common weights only for the order-four example. These choices are confined to the lower bounds.

Use $c$ from the explicit input rounded entrywise to 48 decimal places. Solve for the quadrature weights through degree $p-1$, retaining rounded free variables. Impose row sums $c$ on both triangular matrices with zero first row. For order three impose $b^TXc=\beta^TXc=1/6$ on each $X=A,T$. Common nodes reduce all remaining conditions to the quadratures.

For order four, set $\beta=b$. Choose a column vector $l$ with
$$
l^T\mathbf1=1/2,\quad l^Tc=1/6,\quad l^Tc^2=1/12,\quad l_5=0.
$$
Keep the free coordinate from the rounded explicit left product. Write $g=b\circ(\mathbf1-c)$. Its first three moments agree with those of $l$ by quadrature. Set $\tilde l=g+\theta(l-g)$, with $\theta$ chosen so $\tilde l_5=b_5 T_{55}$ using the rounded seed value of $T_{55}$. Here $g_5\ne0$.
For each $X=A,T$ solve the linear equations for row sums and
$$
b^TA=l^T,\quad b^TT=\tilde l^T,\quad
b^T(c\circ Xc)=1/8,\quad l^TXc=1/24.
$$
Since $g^TXc=1/6-1/8=1/24$, also $\tilde l^TXc=1/24$. This covers all mixed chains. The quadrature and the other displayed equations cover stars, Y-trees and forks. The elimination routine checks consistency after substitution.

The exact coefficients in `submission/` are the witnesses, independently of the reconstruction. For each colored rooted tree $\tau$ of order at most $p$, `verify.py` takes the entrywise product of its children's vectors (ones for an empty product) and applies the augmented matrix of the root color. It tests that the output entry is $1/\gamma(\tau)$ with $\gamma(\tau)=|\tau|\prod_j\gamma(\tau_j)$. Child multisets enumerate all non-plane colored trees exactly once. The counts by degree are 2, 4, 14, 52. The verifier checks every sign after solving $G[v,P,Q]=[\mathbf1,rS,10r\tilde S]$ by rational substitution. There is no tolerance. All nonnegative tableaus have diagonal entries of $G$ at least one.

| $s,p$ | Exact feasible numerator over $10^{24}$ | Tree equalities | Positive / zero entries in $v,P,Q$ | Negative entry one grid step higher |
|---|---:|---:|---:|---|
| 4,3 | 283670137956955972917686 | 20 | 28 / 27 | $P_{5,2}$ |
| 5,4 | 200086605759316674323554 | 72 | 40 / 38 | $Q_{5,1}$ |

Indices are one-based. Failure one grid step higher is specific to that witness. Downward closure follows as well. If $r$ is admissible, for $0<\lambda<1$ write $G(\lambda r)=G(r)[I-(1-\lambda)B]$. The second factor has nonnegative inverse by a Neumann series. This preserves all required signs, with an extra factor $\lambda$ on $P,Q$.

## 5. Scope

Sections 1–3 bound every positive admissible radius, hence the supremum. Section 4 supplies feasible pairs. Both inequalities leave gaps. These are partial results under clauses (b)(i) and (b)(ii) of the original problem. The pinned six-decimal numerical scores have not increased. The proofs are mathematical arguments with supporting exact computations, without a formal proof-assistant certificate.
