# The four-rank stress inequality

Use the definitions in [the energy comparison](energy.md). We will apply the bound at $p<.03$.

## A stress supported on four ranks

The following construction does not use the six-site projector. Put $p=\max_i |Y_i|^2$, $W=\sum_i|Y_i|^4$, $D_*=\sum_i|Y_i+Y_{i+1}|^2$, $\tau_i=|Y_i-Y_{i+1}|^2$ and $T=\sum_i\tau_i^2$, extending $Y$ by zero and the reference gaps $l_i$ by infinity. Let $\rho_i=1-l_i^{-3}$ and $J=\sum_i\rho_i\tau_i$. Use positive constants $b_k$ for $2\le k\le4$ and $A=\sum b_k/k$.

For the block $I$ of $k$ gaps at an edge write $H_I$ for the average of its $\tau_i$, $L_I$ for its maximum gap, $D_I$ for the sum of the gaps, and $B_k$ for the operator of averaging over the moving block. Use the stresses
$$
 \mu_I=-b_k H_I (D_I/k)^2 L_I^{-3},\qquad
 \mu_i=l_i^2\sum_{k=2}^4\frac{b_k}k (B_k^*(L_I^{-3}H_I))_i
$$
on longer and nearest edges respectively. They are set to zero on missing edges. Thus $-4b_k p\le\mu_I\le0$, $0\le\mu_i\le4Ap$. Put $t_I=z_I/D_I-1$, $s_I=|\Delta Y_I|^2/D_I^2$ on every actual edge. Then $\sum\mu_I t_I/D_I=0$ over all four ranks because the coefficient of each axial gap excess $z_i-l_i$ vanishes.

Suppose the scalar bounds on each stressed edge are
$$
 \Phi(t,s)-\mu t\ge -C_k\mu^2+.75\mu s-E_k s^2,
$$
with $C_1$ for nearest edges. On the remaining ranks use the last term alone. For the nearest edges weighted Cauchy gives
$$
 \sum_i \mu_i^2/l_i
 \le A\sum_k(b_k/k)\sum_I L_I^{-3}H_I^2,
$$
since $l_i^3\le L_I^3$ for $i\in I$. Their mixed term satisfies
$$
 \sum_i \mu_i s_i/l_i\ge
 \sum_k (b_k/k)\sum_I L_I^{-4}H_I^2 .
$$
The longer stress squares satisfy $\sum_{|I|=k}\mu_I^2/D_I\le (b_k^2/k)\sum_I L_I^{-3}H_I^2$ since $D_I/k\le L_I$. Define $a_k=(b_k/k)(.75-C_1 A-C_k b_k)$, to be positive. As $1-L_I^{-4}\le(4/3)(1-L_I^{-3})$, the combined contribution excluding longer mixed terms and all $s^2$ losses is at least
$$
 \sum_k a_k\sum_I H_I^2
    -\sum_k(b_k/k)\sum_I (1-L_I^{-3}) H_I^2 .                 \tag{1}
$$
Sums here can include all integer translates, since terms for blocks meeting an infinite gap have nonpositive net right side.

If $|\rho_{i+1}-\rho_i|\le\eta$, the last inner sum is at most $4p J+(k-1)\eta T$ by Jensen, $0\le\tau_i\le4p$ and counting the $k$ blocks per gap. Also
$$
 \sum_I H_I^2\ge T-\frac{k^2-1}{12}64pD_*,
$$
since pairwise variance and telescoping cost at most $(k^2-1)/12$ times the squared norm of the first difference of $\tau$. That norm squared is at most $16p\sum_i|Y_i-Y_{i+2}|^2\le64pD_*$ by factoring the difference of squared norms after reversing one edge.

The even mixed losses on ranks 2 and 4 are bounded by $3p D_* \sum_{k=2,4} b_k/k$, using $|\mu_I|\le4b_k p$ and $\sum_{|I|=k}|\Delta Y_I|^2\le k^2D_*$ by alternating telescoping. For rank three, Cauchy, $\sum H_I^2\le T\le16W$ and $\sum_{|I|=k}|\Delta Y_I|^4\le16W$ give an upper loss of $16(.75)b_3 W/27$. The $E_k$ terms cost $E_1 T+16W\sum_{k\ge2}E_k/k^5$.

Take
$$
   (b_2,b_3,b_4)=(.74,.47,.32),\quad C_1=.29,\quad
   C_2=C_3=C_4=.257,\quad E_1=.216,\quad E_{k\ge2}=.26.
$$
We prove the scalar conditions when $p\le .032$. First $\Phi(t,s)\ge -E s^2$ for either $(s_{\max},E)=(.128,.216),(.038,.203)$ and $0\le s\le s_{\max}$. At $t=-1$ the claim follows from $s<1/4$. For an interior minimum use $1+t=r^3$, $s=r^2-r^6$, $3r^4\ge1$ as in [the scalar proof](energy.md). Then $r\in[r_0,1]$ with $r_0=.963,.99$ respectively by monotonicity. The [checker](uniform13_check.py) verifies positivity of the Bernstein coefficients of $r(\Phi+E s^2)/(1-r)^2$ on the interval, by polynomial expansion and cancellation.

Now use the last estimate on $\sqrt{1-\mu}(1+t)-1,(1-\mu)s$ by factoring out the square root in the reciprocal term. The lower bound for $\Phi-\mu t$ is
$$
 -\frac{\mu^2}{(1+\sqrt{1-\mu})^2}
 +\frac{1-(1-\mu)^{3/2}}2 s-E(1-\mu)^{5/2}s^2.
$$
On nearest edges $\sqrt{1-\mu}>.96$ and the scaled $s$ does not exceed $.128$. Use Taylor's formula to bound the middle coefficient below by $.75\mu-3\mu^2/(16\cdot.96)$. On all other edges $1\le1-\mu\le1.095$, $s\le .032$, so use the smaller range $.038$ and the denominator 16 instead. These prove the stated constants.

For the final estimate take $p\le.03$ and use $E_1=.214$ instead of $.216$. Indeed $s\le.12$ and the same scalar test with $r_0=.965$ in [the checker](uniform15_check.py) suffices. On nearest edges the rescaling only decreases $s$. At $\eta=.00178$ we have $a_k>0$ and $\sum a_k-E_1-3\eta A>.035$. We use

$$
 T\ge16W-24p D_*.
$$
Indeed $\tau_i=2(w_i+w_{i+1})-|Y_i+Y_{i+1}|^2$ with $w_i=|Y_i|^2$, so squaring costs at most $8p|Y_i+Y_{i+1}|^2$ from the cross term. Also $4(w_i+w_{i+1})^2=8(w_i^2+w_{i+1}^2)-4(w_i-w_{i+1})^2$, and the last loss is at most $16p|Y_i+Y_{i+1}|^2$.

The [last step of the proof](proof.md) uses this bound multiplied by $.035$ and charges rank two separately. For explicitness the coefficient of $pD_*$ charged there is at most
$$
 \sum_k a_k(k^2-1)64/12 + 3(b_2/2+b_4/4) + 24(.035)+.13,
$$
and the coefficient of $pJ$ is at most $4A$. The first divided by $.69$ and the second are each less than $15.7$. The code checks both inequalities.
