# A six-site pressure bound with an exact alternating mode

This proves (4) of [the energy comparison](energy.md). Throughout, all decimals are exact. Sites are $1,\ldots,6$, edges $(i,j)$ are in lexicographic order with $k=j-i$. Let $D_{ij}$ be the sum of the reference gaps on the edge. The certificate used here is at unit reference gaps, $D_{ij}=k$. Throughout this note every statement about nearby references is restricted to **normalized** reference gaps $\ell_s\ge1$, so $D_{ij}=\sum_{s=i}^{j-1}\ell_s\ge k$. This restriction concerns the reference only. Actual consecutive axial gaps are arbitrary nonnegative numbers, with sums $z_{ij}$. Let $Y_i$ be arbitrary vectors and $v_i=(-1)^{i-1}$. Use the edge weights
$$
 1000p=(110,232,230,500,1000,239,268,540,500,302,268,230,239,232,110).
$$
For a site $i$, $T_i$ is twice the sum of $p_{ij}/k^3$ on its incident odd-rank edges, using both orientations, so $T_0=\sum T_i=4(1+1/27+1/125)$. Put $f_i=T_i/T_0$, $F=\mathrm{diag}(f)$, $U=F[Y]=\sum f_i |Y_i|^2$. Define $G$ by
$$
 G[Y]=\sum_i T_i |Y_i|^2+
 \sum_{i<j}\big(A_{ij}-.0014{\bf1}_{k=1}-.0045{\bf1}_{k=5}\big)
                         |Y_i-(-1)^kY_j|^2 ,
$$
$$
 10000 A=(260,260,78,0,0,-48,-260,-156,0,-424,-260,78,-48,260,260).
$$
The $A$ terms sum to zero at each rank. They redistribute the local cost without changing the sum over translated windows. The two remaining corrections pay for the Fourier tail.

**Scope of the reference estimates.** The inequality $L_D\preceq L$ below follows term by term from $D_{ij}\ge k$ and $p_{ij}>0$. There is no two-sided neighborhood assertion at unit spacing. In [the transport argument](transport.md) one divides by the shortest reference gap. The path starts at unit gaps and has $\ell_s=1+\theta h_s$ with $0\le h_s\le1$ and $0\le\theta\le e$. The proof uses quantitative transport from the unit certificate, independently of the continuity remarks below. For the enlarged tolerance $e\le .0086$ use [the weighted extension](advance18.md), including its longer-edge estimate. Indeed for $i\le s<j$,
$$
 \frac{\ell_s}{D_{ij}}\le\frac{\ell_s}{k-1+\ell_s}\le\frac{1+e}{k+e}.
$$
This keeps the contribution of the selected gap in the denominator.

The desired bound is
$$
  H:=\sum_{i<j}p_{ij}P_{D_{ij}}(z_{ij},Y_j-Y_i)+\tfrac12 G[Y]
                    \ \ge\ h(U):=\min(.13 U^2,.055 U).
$$
Let $L_D[Y]=\sum p_{ij}|Y_j-Y_i|^2/D_{ij}^3$ and let $L$ denote the uniform reference $D_{ij}=k$. The [auxiliary checker](unified9_aux.py) proves
$$
 G\succ3.7F,\quad L_D\preceq L\prec4.2F,\quad
 C:=G-L,\quad Cv=0,\quad
 C[Y]\ge.23\sum f_i |Z_i|^2,
$$
where $Y_i=v_i a+Z_i$, $a=\sum f_i v_i Y_i$. The last check uses $C-.23F+(Fv)(Fv)^\top\succ0$ on the subspace orthogonal to $Fv$. We also have $\min f_i>.06$ and $(1/f_i+1/f_j)/k^2<23$ on every edge. A test on scalar matrices extends to arbitrary $Y_i$ by summing over coordinates. All matrix checks use positive leading minors by integral fraction-free elimination after clearing denominators.

## 1. The finite cover away from the alternating degeneracy

Any gap above 8 may be cut to 8 since every spanning edge remains longer axially than its reference distance and $\partial_zP_D\ge0$ there. On the cube $[0,8]^5$ use [the breadth-first tree](unified9_cover.gz). A value $-1$ splits at the midpoint of coordinate $1+(\text{depth}\bmod5)$, counting depth from zero. At each level the children of the split boxes consist of all lower halves followed by all upper halves in parent order. A value zero requires every lower endpoint to be at least $1023/1024$, treated in §§2–3.

A nonempty list encodes one or more supporting lines, indexed from $j=0$ with slopes $\lambda_j=.07/3^j$. The list entries are the fifteen numerators of positive tangents $a_e$ of denominator $2^{38}$ for that line. For each such entry verify
$$
 G-2\lambda_j F-\sum_e p_e a_e^3(e_i-e_l)(e_i-e_l)^\top\succ0,\qquad e=(i,l),
$$
and at all 32 corners of the box verify
$$
 \sum_e p_e\left(\tfrac32 a_e-\tfrac12a_e^3z_e^2-2/k+z_e/k^2\right)+b_j>10^{-13}.
$$
Here $b_j=.9\lambda_j^2$ except for the last line, where $b_j=0$. The scalar is concave in all five gaps. By the tangent $1/r\ge(3a-a^3r^2)/2$, these inequalities imply $H\ge\lambda_j U-b_j$ at the uniform reference. They still imply it for all sufficiently small changes of reference by the strict vertex margin and finiteness, since the matrix is unchanged.

The last line dominates all further lines. The supremum of the infinite set of lines $\lambda_j U-.9\lambda_j^2$ dominates $h(U)$. Indeed consecutive intersections are at $U=1.2\lambda_j$, with value $.3\lambda_j^2>.13 U^2$. At $U=.055/.13$ the top line exceeds $.055U$ and its slope is larger. Concavity of each line minus $.13 U^2$ on the intervening intervals gives the result down to $U=0$ by continuity.

The [integer verifier](unified9_check.py) reconstructs the cube with units $2^{-25}$ and checks all 91,333 nodes, including 45,492 supported boxes, 175 local boxes and 45,666 splits. It checks 96,306 matrix tangents and 3,081,792 individual vertices. The number of splits and leaves and exhaustion of the input are also checked. The optional [generator](unified9_build.py) uses floating-point proposals only. The tree and the integer test together supply the certificate.

## 2. Local boxes and small transverse amplitude

Assume all actual axial gaps are at least $1023/1024$. Clip them from above at $1.004$. This cannot increase $H$ because during clipping any spanning edge has axial length at least $k+.004-4/1024>k$ and thus at least $D_{ij}$ for sufficiently close references. Write
$$
 t_e=z_e/D_e-1,\quad s_e=|Y_j-Y_i|^2/D_e^2,\quad
 \langle b,c\rangle_D=\sum_e (p_e/D_e)b_ec_e .
$$
We have $-.001\le t_e\le.0041$. The identity
$$
 H=\sum_e(p_e/D_e)\Phi(t_e,s_e)+\tfrac12(G-L_D)[Y]
$$
uses $\Phi$ defined in [energy](energy.md). The $U=0$ case is immediate by $\Phi(t,0)=t^2/(1+t)$. Otherwise put $\nu=F[Z]$ and $x=\sqrt{\nu/U}\in[0,1]$, so $|a|^2=U-\nu$.

For $0<U\le.0015$ we have $s_e\le23U\le.0345$. On this rectangle,
$$
       \Phi(t,s)\ge.98t^2+1.5ts+.33s^2 .
$$
Indeed the value at zero transverse argument is at least $.995t^2$. The first derivative in $s$ there is at least $1.5t-3.1t^2$ by Taylor, and the second-order remainder is at least $.333 s^2$ by the lower bound $(3/8)((1.0041)^2+.0345)^{-5/2}$. Use $3.1t^2s\le.015t^2+.003s^2$.

All $t$ lie in the span of the five columns of the matrix $B_{e,l}={\bf1}_{i\le l<j}/D_e$. With $\Pi_D$ the orthogonal projector onto these columns in the edge product above, completing a square gives
$$
 H\ge .115\nu+\langle s,R_Ds\rangle_D,\qquad
             R_D=.33I-.58\Pi_D .
$$
The columns have full rank on the consecutive edges. Write $h_{0,e}=(v_j-v_i)^2/D_e^2$ and define the symmetric site matrix $M_D$ by $M_D[Y]=\langle s,R_D h_0\rangle_D$. Put $\kappa=M_D[v]$. The [rational matrix checks](unified9_aux.py) at the uniform reference give
$$
 .84<\kappa<1,\quad M_D\succ-F,\quad
             \|F^{-1/2}(M_Dv-\kappa Fv)\|<.25.
$$
These strict inequalities persist on a reference neighborhood by continuity of the weighted projector. The code uses $\Pi_D=B(B^\top W B)^{-1}B^\top W$ with $W=\mathrm{diag}(p_e/D_e)$. In particular
$$
 M_D[Y]\ge \kappa(U-\nu)-.5\sqrt{U\nu}-\nu.
$$

For $x\ge.57$ use $\|s\|_D^2\le23U\,L_D[Y]<23\cdot4.2U^2$ and $R_D\succeq-.25I$. This gives $H/U^2\ge.115(.57)^2/.0015-.25\cdot23\cdot4.2>.13$.

For $x\le.57$ we have
$$
 \|s-Uh_0\|_D\le 8.2\sqrt{U\nu}+(9.84+4.02)\nu
        \le16.2\sqrt{U\nu}.
$$
Indeed the cross term in the squared differences has norm at most $4\sqrt{U L_D[Z]}$. The pure $Z$ term has norm at most $\sqrt{23\cdot4.2}\,\nu$, and the remaining term is $-\nu h_0$ with $\|h_0\|_D^2\le16(1+3^{-5}+5^{-5})<16.1$. Expand about $Uh_0$. Then
$$
 H\ge.115\nu+2U M_D[Y]-\kappa U^2-.25(16.2)^2U\nu .
$$
After division by $U^2$ the result is at least $.84-x+7x^2>.13$. This proves the required small-amplitude comparison.

## 3. Local boxes and larger amplitudes

For $t\ge-.001$ and all $s\ge0$ we have
$$
        \Phi(t,s)\ge-.00152s+.37s^2/(1+s).
$$
Indeed $\partial_s\Phi(t,s)\ge\partial_s\Phi(0,s)-.00152$ by comparing the inverse cubes at $t=-.001$ and zero, whose difference is largest at $s=0$. Also $\Phi(t,0)\ge0$ and $\Phi(0,s)(1+s)/s^2\ge3/8$ by setting $r=\sqrt{1+s}$, as the ratio is $r(r+2)/(2(r+1)^2)$.

For the nearest-neighbor part $J$ of $L$ at the uniform reference one has $J[v]=4$, $\|F^{-1/2}(Jv-4Fv)\|<.25$ by the exact check. Its actual counterpart $J_D$ has $J_D[Y]\ge J[Y]-.01U$ for all sufficiently close references. Thus
$$
          J_D[Y]\ge U\max(0,3.99-4x^2-.5x).
$$
Retain only nearest-neighbor terms for the nonlinear positive part, using Cauchy–Schwarz with total weight $\sum_{k=1\ {\rm edges}}p_e/D_e\le1$. Since $L_D[Y]\le4.2U$, this proves
$$
 \frac{H}{U}\ge .115x^2-.00152\cdot4.2+
       \frac{.37U}{1+4.2U}\max(0,3.99-4x^2-.5x)^2.
$$
It suffices to compare this lower bound with $.13U$ at $.0015$ and $.055/.13$. Between them the difference is concave in $U$ and thereafter the lower bound is increasing while $h(U)/U$ stays fixed. The script checks each endpoint on 1000 consecutive closed intervals of $x\in[0,1]$, taking $x$ at the left in the first term and at the right inside the maximum. All comparisons are strict. This proves (4) on the local boxes and completes the window argument.

## 4. The two bounds actually used

Use the notation $D,z,p,G,F,U,Y$ of the uniform six-site certificate and write $H_{\rm win}$ for its left-hand side. At the uniform reference $D=k$ we have, simultaneously for the two pairs $(a,b)$ below,
$$
 H_{\rm win}\ge h_{a,b}(U):=\min(aU^2,bU),
 \qquad (a,b)=(.2,.052),\quad(.17,.0565).                         \tag{1}
$$
Indeed the original tangent tree verifies the **same lines** as before. At each intersection at $1.2\lambda_j$ the value is $.3\lambda_j^2>.2(1.2\lambda_j)^2$. At $b/a$ compare the top line by $(.07-b)b/a>.9(.07)^2$. Between intersections use concavity of a line minus $aU^2$, and the terminal line still dominates all subsequent lines. On local boxes for small $U$, both final lower estimates of [§2](unified9_window.md) exceed $.2$. For large $U$ repeat the endpoint check of §3 there at $.0015$ and $b/a$ for each pair. The [additional checker](unified12_check.py) verifies these scalar inequalities.
