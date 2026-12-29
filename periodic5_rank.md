# Uniform sorting bound in the rational limit with nonzero scaled detuning

This lemma supplements [PC-091312](problem.json) and uses the sorting permutation in [Zhang and Cui, §§2 and 6–8](https://github.com/DelicateNorman/two-gap-erasure/blob/80aab1cfa836b08a02a11ab8c29e885b3fd8df29/proof.md). Put $b=\log 2$. Suppose there are $m_n$ copies of the gap $x_n$ and $n-m_n$ of $y_n$, with both counts at least $\eta n$ for a fixed $\eta>0$. Take $x_n\to x>0$, $y_n\to y\ge0$. Suppose
$$
 \frac{y_n}{x_n}=\frac pq+\frac{H_n}{q\sqrt n},
 \quad H_n\to H\ne0,\qquad
 \frac b{x_n}=\frac jq+\frac{D_n}{\sqrt n},\quad \sup_n|D_n|<\infty ,
 \tag{1}
$$
where the fixed integers satisfy $p\ge0,\ q,j\ge1,\ \gcd(p,q)=1$. Nonnegative gaps are understood. In particular $p=0$ is allowed. Neither irrationality nor generic absence of ties is assumed.

**Lemma.** Sort the input eigenvalues in decreasing order, filling the output system-zero block in increasing bath energy and then the system-one block in the same order. Write $E,F$ for the input and output bath energies, $\mu=\mathbb E_1 E$, and $Z=(E-\mu)/\sqrt n$, without variance standardization. For all sufficiently large $n$, all input ranks in the central window $|Z|\le\log n$ go to system zero and satisfy
$$
 \left|\sqrt n(F-E-b)\right|\le C(1+|Z|).                  \tag{2}
$$
The erasure error is superpolynomially small. The squares of $\sqrt n(F-E-b)$ under the input law are uniformly integrable, and on any subsequence with $\sqrt n(F-E-b)\Rightarrow T$ one has
$$
 n(Q-b)\ \longrightarrow\ \tfrac12\mathbb E T^2.           \tag{3}
$$
The same statement holds using the corrected log ratio of the proposal in the convergence assumption. The lemma does not select a unique limit law. Its constants may depend on all the fixed parameters in (1), including a positive lower bound on $|H_n|$ for large $n$.

## 1. A fixed translation compares cumulative ranks

In this proof suppress the subscript $n$ on the gaps. For $z=(K,J)\in\mathbb Z^2$ write $\mathcal E(z)=xK+yJ$ and $M(z)=\binom{m_n}K\binom{n-m_n}J$, with out-of-range multiplicities zero. Let $N_\diamond(e)$ count bath states with $\mathcal E\diamond e$, where $\diamond$ means either $<$ or $\le$.

For each real $|e-\mu|\le\sqrt n\log n$ choose $\beta$ so that $e=\mu_\beta=\mathbb E_\beta E$. This is possible with $3/4\le\beta\le5/4$ and
$$
 |\beta-1|\le C |Z_e|/\sqrt n,\qquad Z_e=(e-\mu)/\sqrt n.
$$
Indeed $-\partial_\beta\mu_\beta=\operatorname{Var}_\beta E\asymp n$ throughout that fixed interval by the positive first gap and its positive fraction. Under this tilt the two counts are independent binomials with probability masses $u(K),v(J)$, means $\bar K,\bar J$, and success probabilities $1/(1+e^{\beta x}),1/(1+e^{\beta y})$. These probabilities belong to a fixed compact subinterval of $(0,1)$ even when $y\to0$. Write $A=\mathcal Z_\beta e^{\beta e}$ for the partition function times the exponential factor.

Fix integers $k,l$ with $qk+pl=j$ and put
$$
 d_n=kx+ly=b+x(lH_n/q-D_n)/\sqrt n .
$$
Define $g_\diamond(K,J)=\exp(\beta(\mathcal E(K,J)-e))\,\mathbf1_{\mathcal E(K,J)\diamond e}$. A translation on the whole count lattice gives the exact formulas
$$
 \begin{aligned}
 N_\diamond(e)/A&=\sum_{K,J} g_\diamond(K,J)u(K)v(J),\\
 N_\diamond(e+d_n)/A&=e^{\beta d_n}
 \sum_{K,J}g_\diamond(K,J)u(K+k)v(J+l).
 \end{aligned}                                                \tag{4}
$$
This includes any boundary terms because the probability masses are extended by zero.

Uniformly in $\beta$ in the stated interval,
$$
 \|u\|_\infty=O(n^{-1/2}),\quad
 \|u(\cdot+k)-u\|_\infty=O(n^{-1}),\quad
 \|v(\cdot+l)-v\|_1=O(n^{-1/2}).
$$
For the first two, the binomial characteristic function has modulus at most $\exp(-cn t^2)$ on $[-\pi,\pi]$ by the one-spin formula. Fourier inversion gives the estimates, with the extra factor $|e^{ikt}-1|\le |kt|$ for the difference. For the last, use unimodality and $\|v\|_\infty=O(n^{-1/2})$, since the sum of absolute unit differences is twice the maximum. For every fixed $J$ we have $\sum_K g_\diamond(K,J)\le(1-e^{-\beta x})^{-1}$ by a geometric progression. Thus the first sum in (4) is $O(n^{-1/2})$ and translating the probability masses changes that sum by at most
$$
 C\left(\|u(\cdot+k)-u\|_\infty\|v(\cdot+l)\|_1+
             \|u\|_\infty\|v(\cdot+l)-v\|_1\right)=O(n^{-1}).
$$
Since $e^{\beta d_n}=2+O((1+|Z_e|)/\sqrt n)$ this proves, with one fixed $C_0$,
$$
 |N_\diamond(e+d_n)-2N_\diamond(e)|
 \le C_0 A(1+|Z_e|)/n .                                      \tag{5}
$$

## 2. Both sides of the shifted threshold contain enough states

Put $s=e+d_n$. On the integer line $qK+pJ=m$ the energy is
$$
 \mathcal E=(x/q)(m+H_n J/\sqrt n).
$$
Choose $m$ to be a nearest integer to $qs/x-H_n\bar J/\sqrt n$. The real solution at energy $s$ on this line has
$$
 J_0=\frac{\sqrt n}{H_n}(qs/x-m),\qquad K_0=(m-pJ_0)/q .
$$
Hence $|J_0-\bar J|\le\sqrt n/(2|H_n|)$ and, since $x\bar K+y\bar J=e$, also $|K_0-\bar K|\le C\sqrt n$. Integer points exist by coprimality, spaced by $(-p,q)$, with absolute energy step
$$
 \Delta_n=x |H_n|/\sqrt n .
$$
Consequently on either strict side of $s$ the nearest $L$ points lie within $L\Delta_n$, including when $s$ is exactly attained on this line.

For every $L\le(\log n)^2$ these points have both coordinates within a fixed multiple of $\sqrt n$ of their respective means, uniformly for large $n$. Thus they are in range and each has tilted mass at least $c/n$. To see the uniform lower bound, for a binomial of size $m'\ge\eta n$ and parameter $a$ in the fixed compact interval, Stirling's bounds give at count $m'v$ in this range a lower bound $c n^{-1/2}e^{-m'D(v\Vert a)}$. The binary divergence is at most $C(v-a)^2$ here by Taylor's formula, so the exponent is bounded. Multiply the two bounds. As $|\mathcal E-e|\le |d_n|+(\log n)^2\Delta_n=O(1)$, each such point contributes at least $c_1 A/n$ bath states.

Choose $L=\lceil (1+C_0/c_1)(1+|Z_e|)\rceil$, which is eventually below $(\log n)^2$. With $h_n=(L+1)\Delta_n$, comparison of the two strict sides with (5) gives
$$
 N_\le(s-h_n)<2N_<(e),\qquad
 N_\le(s+h_n)>2N_\le(e).                                     \tag{6}
$$
For the first inequality subtract the $L$ interior points below $s$ from $N_<(s)$. For the second add the $L$ points above $s$ to $N_\le(s)$. No bound on the multiplicity exactly at $s$ or $e$ is required. Both statements hold also for real thresholds not attained by any bath state.

The mean energy under uniform counting exceeds $\mu$ by at least $cn$, using only the first species. By Hoeffding, $2N_\le(e)<2^n$ on the whole central window for large $n$. There the input ranks at energy $e$ range from $2N_<(e)+1$ through $2N_\le(e)$, so (6) places all corresponding output energies in $(s-h_n,s+h_n]$. This proves (2).

## 3. Heat and the two tails

Let $P$ be the input spectral law on the permutation, and $R$ the reference output law with system probabilities $(1-\epsilon,\epsilon)$, $\epsilon=n^{-4}$, and Gibbs bath. Input Hoeffding concentration gives $P(|Z|>\log n)\le C e^{-c\log^2 n}$, so the erasure error is at most this quantity. Also $P(|Z|>t)\le C e^{-c t^2}$ for every $t\ge0$. On the window, (2) therefore gives uniform integrability even for every fixed power of the scaled error. Outside it $|F-E-b|\le Cn$, enough by the superpolynomial tail.

For the exponential part of the heat identity, take $e_\pm=\mu\pm\sqrt n\log n$. The upper inequality in (6) at $e_-$ gives $N_\le(e_-+d_n+h_n)>2N_\le(e_-)$. The inner output window $|F-\mu|\le \frac12\sqrt n\log n$ lies strictly above that lower threshold and below $e_+$. Every system-zero rank in this inner window is therefore greater than $2N_\le(e_-)$ and at most $N_\le(e_+)\le2N_\le(e_+)$. Its input belongs to the central window. Consequently the $R$-mass of the input complement is at most $\epsilon+C e^{-c\log^2 n}$.

As in [the proposal, Eq. (4)](https://github.com/DelicateNorman/two-gap-erasure/blob/80aab1cfa836b08a02a11ab8c29e885b3fd8df29/proof.md), write $W=\log(P/R)=F-E-b-\log r^S$ at the output system label, and $g(w)=e^{-w}-1+w$. Then
$$
 n(Q-b)=n\mathbb E_P g(W)+o(1).
$$
Here $|W|=O(n)$ everywhere. The input complement contributes $o(1)$ using both tail estimates and $e^{-W}P=R$. On the window $W=F-E-b+O(\epsilon)$ uniformly and $|W|=O((1+\log n)/\sqrt n)$. Taylor expansion and the bounded scaled second moments now yield
$$
 n(Q-b)=\tfrac12\mathbb E_P\left[(\sqrt n(F-E-b))^2\right]+o(1).
$$
Uniform integrability gives (3). The same conclusion holds for this bath's optimal feasible unitary since [the proposal, Eq. (17)](https://github.com/DelicateNorman/two-gap-erasure/blob/80aab1cfa836b08a02a11ab8c29e885b3fd8df29/proof.md) bounds the scaled slack by $O(n\cdot n\epsilon)=O(n^{-2})$.

The proof requires nonvanishing scaled detuning and positive limiting lower bounds on both species fractions. It gives no uniform estimate as these bounds degenerate.
