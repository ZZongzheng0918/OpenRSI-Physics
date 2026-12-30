# An independent optimality check for the cotangent curves

This note concerns the obstruction formulas of [Yu's proposal](https://github.com/hmyuuu/OP/blob/7d74cfafb819b0ac37b64019867faa3536e70d6c/proposals/op-0083-multiphase-drift-alarm-exponent/sources.md) and [Yu's Theorem A](https://github.com/hmyuuu/OP/blob/dab4bc1ee33d34ffa984d5e5d7ebe18cc5ec0852/problems/op-0083-multiphase-drift-alarm-exponent/proof.md). It is optional for [the main proof](solution.md). The following argument allows every covering pattern and also explains the interval choice in §3.

Consider $x(t)=\sum_\tau a_\tau\cot(t-\tau)$ with finitely many distinct poles modulo $\pi$, $a_\tau\in\mathbb R^d$, $\sum_\tau a_\tau=0$. Set $h_\tau=\max(0,\max_j a_{\tau j})$, $C=\sum_\tau h_\tau$. Suppose $\|x(t)\|_\infty\ge1$ for almost all $t$. Then $C\ge1/L_d$.

Indeed $C=0$ would force every coordinate of every residue to vanish. Put
$$
 c_{0\tau}=h_\tau,\qquad c_{j\tau}=h_\tau-a_{\tau j},\qquad
 Y_j(t)=-\sum_\tau c_{j\tau}\cot(t-\tau).
$$
The coefficients in each of the $d+1$ rows are nonnegative and sum to $C$. Also $x_j=Y_j-Y_0$. For $t$ uniform on $[0,\pi)$, every $Y_j$ has the centered Cauchy law of scale $C$. To see this, use $C_\tau(z)$ of §1 to continue $Y_j$ into the disk. It has positive imaginary part and value $iC$ at zero. For any $b>0$ apply the mean value property to the bounded harmonic function $\operatorname{Re}\psi_b(Y_j(z)/C)$ of §3. Its radial boundary values are $\mathbf1_{\{|Y_j|<Cb\}}$ except at finitely many points since the rational map is nonconstant. Thus
$$
 \Pr(|Y_j|<Cb)=\frac2\pi\arctan b.
$$
Translation of the interval proves the whole asserted law by the same argument. No independence is used.

Take $b_0=\tan(du)$ and $b_i=\cot u$ for $i\ge1$, with minimizing $u$. Then $\sum_{j=0}^d\Pr(|Y_j|\ge C b_j)=1$. If $C<1/L_d$, enlarge the $b_j$ by a common factor $r>1$ with $CrL_d<1$. The sum of the new exceedance probabilities is strictly less than one. Thus on a set of positive measure every $|Y_j|<Crb_j$, whence $|x_i|<Cr(b_0+b_i)<1$ simultaneously, a contradiction. Equality in the cost bound forces the original exceedance events to partition almost surely. The regular curve attains this bound.
