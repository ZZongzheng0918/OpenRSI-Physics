# Transport of the six-site inequality

Use the [uniform window and its two supporting bounds](unified9_window.md).

Normalize the minimum of the five reference lengths to one. Set $l_i=1+\theta h_i$, $0\le h_i\le1$, $0\le\theta\le e\le.007$ with the final reference lengths at $\theta=e$. Interpolate the actual axial gaps $z_i$ **backwards** from arbitrary final nonnegative values by
$$
 z_i'=h_i\alpha(x_i),\qquad x_i=z_i/l_i,\qquad \alpha(x)=\min(2x,1).
$$
The right side is Lipschitz and vanishes at zero, so positive gaps stay positive and zero gaps stay zero. Transverse coordinates are fixed. A collision persists and makes the estimate trivial.

On an edge with reference sum $D$ and actual sum $z$ set
$$
 r=z/D,\quad s=|\Delta Y|^2/D^2,\quad R=\sqrt{r^2+s},\quad
 \Phi=1/R-2+r+s/2,\qquad g(r)=(1-2r)_+ .
$$
Use bars for averages with weights $l_i/D$ along the edge and put $\eta_i=h_i/l_i$. The exact derivative is
$$
 -D(P_D(z,\Delta Y))'=2(r-1)\bar\eta+(r/R^3-1)\overline{\eta\alpha}.
$$
Here $P_D=1/\sqrt{z^2+|\Delta Y|^2}-2/D+z/D^2$.

Write $C=4.025$ in this section and $K=\Phi+\kappa s^j$. The bounds below hold for $(j,\kappa)=(2,2.2),(1,1)$ and also $(2,.26)$ if $s\le.24$. We claim
$$
 -D(P_D)'\le
 \begin{cases}
   CK-.5g(r)&\text{nearest edge},\\
   CK+.35\overline{g(x)}&\text{other edges}.
 \end{cases}                                                   \tag{3}
$$

For $0\le r\le1$, use $\overline{\eta\alpha}\le\bar\eta$ and $\overline{\eta\alpha}\le\min(1,2r)$ to bound the derivative from above by $\min(1,2r)(2r-3+r/R^3)_+$. We prove this is at most $CK-.5g(r)$.

* For $r\ge.5$ we have $K\ge0$ by the global scalar bounds in [the energy bound](energy.md) and, in the restricted regime, the same [interior minimum check](stress.md) with $s_{\max}=.24$, $r_0=.91$, $E=.26$. At $s=0$ the expression $4\Phi-(2r-3+r/R^3)$ is $(2-1/r)(r-1)^2/r\ge0$. Its derivative in $s$ is $2-2/R^3+1.5r/R^5$, nonnegative because $2R^5-2R^2+.75>0$. Indeed the minimum occurs at $R=(2/5)^{1/3}<.74$ where the value is $.75-(6/5)R^2$. Thus $CK\ge4K\ge4\Phi$ suffices.
* For $r\le.5$ and $R\ge1$ we have $s\ge.75$, and $2r-3+r/R^3<0$. The global scalar bound $\Phi\ge-(37/54)s$ suffices to give $CK\ge.5$. For $0<R\le1$ write $t=r/R$ and $s=R^2(1-t^2)$. The exact Bernstein tests in [the checker](uniform14_check.py) prove positivity of the two polynomials
$$
 V=C[1-2R+tR^2+Rs/2+\kappa R s^j]-R(.5-tR),\qquad
 V-4t^2R^3+6tR^2-2t^2
$$
on the unit square restricted to $Rt\le.5$, and also $s\le.24$ for the last pair only. These are precisely the required tests after multiplication by $R$. The checker elevates to bidegree six and bisects the two coordinates alternately, retaining a box when all Bernstein coefficients are positive and discarding it only if the elementary interval bounds exclude it from the restricted domain.

For $r\ge1$ replace $r/R^3$ by $1/r^2$ in the derivative upper bound. Since $\overline{\eta\alpha}=\bar\eta-\overline{\eta g}$ the result is at most
$$
 2r-3+1/r^2+(1-1/r^2)\overline{g(x)} .
$$
Here $K\ge\Phi\ge(r-1)^2/r$ by monotonicity in $s$. At $\overline{g(x)}=0$ the bound is at most $3(r-1)^2/r$, and at $\overline{g(x)}=1$ it is $2(r-1)\le4(r-1)^2/r+.35$ since $5.65^2<32$. Interpolate linearly. On a nearest edge $g(r)=0$ in this case, completing (3).

Let $p_e$ denote the allocation of edge $e$ in the six-site window. The five rational comparisons
$$
 (1.007)^2\sum_{a\le i<b,\ b-a>1}p_{ab}/(b-a)^2<1.428p_{i,i+1}
$$
give $\sum_{\rm longer}(p_e/D_e)\overline{g(x)}\le1.428\sum_{\rm nearest}(p_e/D_e)g(r)$. Since $.35(1.428)<.5$, summation of (3) gives
$$
 -H_{\rm win}'\le C\sum_e(p_e/D_e)K_e .
$$
By the window bounds $\sum(p_e/D_e)\Phi_e\le H_{\rm win}$, $\sum(p_e/D_e)s_e\le4.2U$ and $\sum(p_e/D_e)s_e^2\le57U^2$ for $U=F[Y]$ with the same site weights $f_i$. Here $H_{\rm win}=\sum p_e P_{D_e}+G[Y]/2$.

A useful refinement is
$$
                     \sum_e (p_e/D_e)s_e^2\le57 U^2.                 \tag{4}
$$
At uniform reference set $d_{ij}=F^{-1/2}(e_j-e_i)$ with $F=\operatorname{diag}(f)$ the site weights. The Gram matrix of the vectors $\sqrt{p_e/k^5}\ d_e\otimes d_e$ has largest eigenvalue below 57. The check is positive definiteness of $\operatorname{diag}(57 k^5/p_e)-[(d_e\cdot d_j)^2]_{e,j}$. Applying the bound to $(F^{1/2}Y)\otimes(F^{1/2}Y)$ proves (4) for scalar $Y$. For vectors sum coordinate contributions to the vector of squared differences, using the triangle inequality in the edge norm. Larger reference distances only decrease the left side.

### Restoring the scale

For $e=.00018$ the two unrestricted estimates and integration give, from either initial uniform bound $h_{a,b}(U)=\min(aU^2,bU)$, the final bound $h_{A,B}(U)$ where
$$
 A=(1-Ce)a-Ce(2.2)57,\qquad B=(1-Ce)b-Ce(4.2).
$$
Indeed add $\min(2.2(57)U^2,4.2U)$ to $H_{\rm win}$ before applying the exponential bound $\exp(-Ce)\ge1-Ce$. In the restricted case replace $2.2$ by $.26$.

Here one uses $\min(a,b)-\min(c,d)\ge\min(a-c,b-d)$. For smaller interpolation lengths the same lower bounds hold.

For a window with minimum reference gap $\ell<1.42$, apply this result after dividing all lengths by $\ell$. The restricted condition suffices because $s\le4(.06)$ throughout in the reduced variables. Restoring lengths gives
$$
 \ell^{-1}h_{A,B}(U/\ell^2)+(1-\ell^{-3})G[Y]/2
 \ \ge\ h_{A,B}(U)+(1.85-\tfrac53 B)(1-\ell^{-3})U ,
$$
by $G\succ3.7F$, $h_{A,B}\le B U$ and $1-\ell^{-5}\le(5/3)(1-\ell^{-3})$.

For any extra length $e-.00018$ in the interpolation use just the linear estimate $-H_{\rm win}'\le4.025(H_{\rm win}+4.2 U)$ in reduced units. Since $h_{A,B}(U)\le.054 U$, the total additional loss in original units is at most $4.025(4.2+.054)(e-.00018)U$. Restoring the scale also gives a gain of at least $1.76(1-\ell^{-3})U$.

For $\ell\ge1.42$ including truncated windows the direct scalar bound gives $[1.85-(32/27)4.2/1.42^3]U\ge(.054+\delta/2)U$. Indeed the scalar lower bound for $P_D$ is $-(32/27)|\Delta Y|^2/D^3$. Absent edges have zero interaction and the full form $G[Y]$ is retained on zero-extended vectors.
