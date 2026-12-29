# Continuous limit of the translated rank difference

Use the [sorting lemma](periodic5_rank.md) and the Gibbs convention of [the original proposal, §§2–3](https://github.com/DelicateNorman/two-gap-erasure/blob/80aab1cfa836b08a02a11ab8c29e885b3fd8df29/proof.md). Suppose
$$
 x_n\to x>0,\quad y_n\to y\ge0,\quad
 H_n=\sqrt n(qy_n/x_n-p)\to H\ne0,\quad
 D_n=\sqrt n(b/x_n-j/q)\to D ,
$$
where $b=\log 2$, $p\ge0,q\ge1,j\ge1$ are fixed integers with $\gcd(p,q)=1$, and $y/x=p/q$. Let $K,J$ be the two thermal excitation counts at inverse temperature one, with means $\bar K,\bar J$. Assume
$$
 \alpha_n=\operatorname{Var}(K)/n\to\alpha>0,\qquad
 \delta_n=\operatorname{Var}(J)/n\to\delta>0 .
$$
Let $\mathcal Z_n$ denote the bath partition function. Use $N_\diamond$ for the unnormalized number of bath states satisfying the threshold relation $\diamond$, either $<$ or $\le$. Fix integers $k,l$ with $qk+pl=j$ and put
$$
 d_n=kx_n+ly_n,\quad \lambda_n=\sqrt n(d_n-b)=x_n(lH_n/q-D_n),
 \qquad\lambda=x(lH/q-D).
$$
For a real threshold $c=\mu+\sqrt n\,z$ with $\mu=x_n\bar K+y_n\bar J$, put
$$
 \theta_n=qc/x_n-H_n\bar J/\sqrt n,\qquad s_n=\{\theta_n\}\in[0,1).
$$
The braces denote fractional part. Here $z$ is scaled by $\sqrt n$, without any additional standardization.

**Proposition.** For either choice of $\diamond$, uniformly for $|z|\le C$ with any fixed $C$,
$$
 \frac{n e^{-c}}{\mathcal Z_n}
 \left[N_\diamond(c)-\tfrac12 N_\diamond(c+d_n)\right]
 =\mathcal F_{k,l}(z,s_n)+o(1),                               \tag{1}
$$
where $\varphi_a$ denotes the centered Gaussian density of **variance** $a$ and
$$
 \begin{aligned}
 U(z,v)&=(z-yv)/x,\qquad f_z(v)=\varphi_\alpha(U(z,v))\varphi_\delta(v),\\
 h_{k,l}(z,v)&=k\,U(z,v)/\alpha+l\,v/\delta-\lambda,\\
 \Psi(t)&=\frac{\exp[-(x/q)\{t\}]}{1-\exp(-x/q)},\\
 \mathcal F_{k,l}(z,s)&=\frac1q\int_{\mathbb R}
        f_z(v)h_{k,l}(z,v)\Psi(s-Hv)\,dv .
 \end{aligned}                                                \tag{2}
$$
This function is continuous on $\mathbb R\times(\mathbb R/\mathbb Z)$. The same endpoint convention must be used for both counts in (1). The result does not justify switching just one convention in a discrete rank comparison.

## 1. Translation and first-order expansion

Write $P_n(a,t)$ for the product binomial mass of $(K,J)=(a,t)$, extended by zero, and write
$$
 u=(a-\bar K)/\sqrt n,\quad v=(t-\bar J)/\sqrt n,\qquad
 w=x_n a+y_n t-c .
$$
Translating the second count by $(k,l)$, including all out-of-range terms as zero, makes the left side of (1) exactly
$$
 n\sum_{a,t\in\mathbb Z} e^w {\bf1}_{w\diamond0}
 \left[P_n(a,t)-e^{\lambda_n/\sqrt n}P_n(a+k,t+l)\right].       \tag{3}
$$
The factor $1/2$ has been absorbed using $e^b=2$.

On fixed bounded sets of $u,v$, the binomial ratio formula gives
$$
 \frac{P_n(a+k,t+l)}{P_n(a,t)}
 =1-\frac{k u/\alpha_n+l v/\delta_n}{\sqrt n}+O(n^{-1}).
$$
Indeed for one count with $m$ trials, probability $\pi$ and $a=m\pi+\sqrt n\,u$, the unit ratio is $(m-a)\pi/[(a+1)(1-\pi)]$. Expanding and multiplying a fixed number of unit ratios, or their reciprocals, gives the claim. Stirling's formula also gives
$$
 nP_n(a,t)=\varphi_{\alpha_n}(u)\varphi_{\delta_n}(v)+o(1)
$$
uniformly there, since both trial counts are comparable to $n$ and both probabilities remain in a compact subinterval of $(0,1)$. Thus the square bracket in (3), times $n^{3/2}$, equals
$$
 \varphi_\alpha(u)\varphi_\delta(v)
 \big(k u/\alpha+l v/\delta-\lambda\big)+o(1).             \tag{4}
$$
Only the leading local Gaussian estimate is needed because the ratio subtraction already gives the extra $n^{-1/2}$.

## 2. Uniform summability

For fixed shifts the square bracket in (3) is bounded in absolute value by
$$
 C_1 n^{-3/2}e^{-c_1(u^2+v^2)} .                             \tag{5}
$$
For one binomial with parameters as above, the mass is at most $C n^{-1/2}e^{-c u^2}$ and the fixed-shift difference is at most $C n^{-1}e^{-c u^2}$. In a fixed interior fraction containing the mean with a fixed buffer, use Stirling's bound with the quadratic lower bound on binary divergence. For unit differences the exact ratio then costs a further factor $C(1+|u|)/\sqrt n$, absorbed by decreasing the Gaussian exponent. Telescope a fixed number of shifts. Outside this fraction, both masses are exponentially small by a binomial deviation bound, absorbing the powers of $n$ after decreasing the exponent again. This covers shifted support boundaries as well. The product estimate follows by adding and subtracting a single shifted factor and using $e^{\lambda_n/\sqrt n}-1=O(n^{-1/2})$.

For fixed $t$ the sum of $e^w$ over $a$ with $w\le0$ is bounded by $(1-e^{-x_n})^{-1}$, and for $w<-M$ it is at most $e^{-M}$ times this bound. The sum over $t$ of $e^{-c_1 v^2}$ is $O(\sqrt n)$. Consequently the part of (3) with $|v|>M$ or $w<-M$ costs at most
$C_2(e^{-c_2 M^2}+e^{-M})$ for $M\ge1$, uniformly in $z$ and large $n$. On the remaining set, $u=(z-y_n v)/x_n+w/(x_n\sqrt n)$ is bounded for bounded $z$.

## 3. Summing along integer lines

Index the lines by $r=qa+pt-\lfloor\theta_n\rfloor\in\mathbb Z$. Exactly on such a line,
$$
 w=(x_n/q)(r-s_n+H_n v).
$$
For $|v|\le M$ and $-M\le w\le0$ only a bounded number of indices $r$ occur. Because $\gcd(p,q)=1$, the allowed values of $t$ on a fixed line form one residue class modulo $q$, so the mesh in $v$ is $q/\sqrt n$. This includes $p=0,q=1$. Formula (4) supplies a factor $1/\sqrt n$ after the prefactor $n$ in (3).

Along any subsequence with $z\to z_0$ and $s_n\to s_0\in[0,1]$, each truncated line sum is therefore a Riemann sum with integral
$$
 \frac1q\int_{|v|\le M,\ -M\le w_0\le0}
 e^{w_0} f_{z_0}(v)h_{k,l}(z_0,v)\,dv,\qquad
 w_0=(x/q)(r-s_0+Hv).
$$
The endpoints are harmless even for exact ties: since $H\ne0$, the moving cutoffs $w=-M,0$ each approach a single point per line. Removing intervals of length $\epsilon$ around the limiting endpoints costs $O_M(\epsilon+n^{-1/2})$, and on the rest the weights and indicators converge uniformly. This also proves equality of the strict and inclusive limits. It does not require the two gaps to have an irrational ratio at finite $n$.

Remove the truncation by §2 and absolute integrability of the limiting Gaussian sums. Summing the geometric progression in $r\le s_0-Hv$ gives precisely $\Psi(s_0-Hv)$. The exceptional equality set in $v$ is countable and does not affect the integral. Dominated convergence yields continuity in $z,s$, including the identification of phases zero and one. Compactness and the subsequence argument now give the uniform error in (1).

## 4. Adjacent translations and normalization check

Another solution of the Bézout equation is $(k-p,l+q)$, shifting $d_n$ by $x_n H_n/\sqrt n$. The corresponding change in (2) is
$$
 \mathcal F_{k-p,l+q}(z,s)-\mathcal F_{k,l}(z,s)
 =-\operatorname{sgn}(H)\sum_{r\in\mathbb Z}
       f_z\!\left(\frac{s-r}{H}\right).                       \tag{6}
$$
Indeed the change of $f_z h_{k,l}$ is $-q f'_z-xH f_z$, using $y/x=p/q$. As a distribution in $v$, $\Psi(s-Hv)$ has smooth derivative $(xH/q)\Psi(s-Hv)$ and jumps of size $-\operatorname{sgn}(H)$ at the displayed arguments. Integration by parts cancels the smooth term and yields (6). In particular this change is strictly negative when the output threshold moves upward, as required by monotonicity of ranks.

An input level with a macroscopic tie on the local $1/n$ count scale can have different strict and inclusive counts individually. The cancellation in (3) explains why (1) remains continuous for either common endpoint convention.
