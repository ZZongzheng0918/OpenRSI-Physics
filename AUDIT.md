# Review of Theorem 1

This is an internal mathematical audit with independent AI-assisted checks of three parts of the argument. Review by Physics Commons is requested. The source is [note 64](https://github.com/ZZongzheng0918/pc-2714-thermal-light-cones/blob/6911732db5ee5d96f48d05341f1692bffc3759d1/research/v64/src/main.tex). The [standalone paper](submission/thermal-windows.pdf) contains the derivations. The audit gives cross-checks, scope and failure tests.

## 1. What is uniform?

For each fixed model class and fixed admissible target exponent choose a single triple $(c,C,\zeta)$ before the interval, Hamiltonian, probes, separation and time. The choice may depend on $d,J,\alpha,\beta$ and the target exponent. There is no uniformity request over inverse temperature, $\alpha$ approaching a transition, or exponents approaching their limiting values. The proof uses no disorder average or translation invariance.

The norm is the symmetric one with a quarter Gibbs power on each side. Transport on the Hilbert space of matrices initially estimates a one-sided vector. Section 5 converts that estimate back by thermal frequency truncation and adjoints. In the last step the two error terms are bounded by $C\exp(-c'h)$ and $C\exp(Ch)(r^{-p}+r^{-u/2})$. Choose $h=1+c''\log r$ with $Cc''<u/2$. Both terms then decay by positive powers. Enlarging $C$ accommodates bounded distances. To impose an arbitrary fixed tolerance at those distances one instead shrinks the time prefactor using the uniform bound on the commutator with the single-site generator.

## 2. Delayed transport at the endpoint (Sections 9–13)

The exponent available at level $n$ is $a=2/(n+2)$. The next level uses $a'=2/(n+3)$, while $v=a/(1+a)=2/(n+4)$ is an intermediate exponent. Replacing $a'$ by $v$ would forfeit the slack used to absorb powers of logarithms. Each induction has finite depth, with $k=n+2$ layers at this step. Set $B=1+v$, $\lambda=1+3v/4$, $\xi=v^2/100$, and $x=iv/4$ for $0\le i< k$. In this paragraph $x$ is the local delay exponent.

| Quantity tested from the delay construction | Value or lower bound |
| --- | --- |
| Last boundary $kv/4$ | $(1-v)/2$ |
| $B-B/2-\lambda/2$ | $v/8>0$ |
| $1+B-5\lambda/2+B/2$ | $-3v/8<0$ |
| $2(B-d)-m$ | $4\xi>0$ |
| $d-(1+h-m/2)$ | $v^2+2vx-3\xi>0$ |
| $B/2-h-m/2$ | $(1-2v)((1-v)/2-x)\ge0$ |

The final row is zero for the two layers at $n=0$. Its use is non-strict. The strict gains elsewhere are only required at each fixed level. The proof separates the point mass of a delayed average before differentiating. At a change of delay both representations are compared to the same true gain. The prefix Hamiltonian cancels before the norm is taken, so the derivative does not incur a volume factor.

The estimate on intervals of length $s^8$ must cover arbitrarily long times. Summing at most $1+t/s^8$ segment costs gives a bound by a fixed power of $1+\log s$ times $s^2+t/s+t/s^6$. With $s=S^{5/4}$ the intercept exponent is $5/2<3$, and both linear terms are $O(t/S)$ after absorption. The spatial advance from the smoothing comparison is paid at the final cut.

## 3. Interpolation and the two sums (Sections 14–15)

**At the endpoint.** Given $\kappa>0$ choose $q=\max(3,\lceil3/\kappa\rceil)$ and $n=3q$. Then $5a/4<1/q$ and $3/(3+q)<\kappa$. The entropy estimate uses $S=w^q$ and $\nu=1/q$. For $T$ between $w^{4q+2}$ and $2w^{4q+2}$, $w^{3q}=O(Tw^{-q})$. The positive thermal power is proportional to $w^{-3(4q+3)}$ and $L$ is of order $w^{4q+3}$. The product of that power with $L^{5/2}$ decays as $w^{-(4q+3)/2}$. The estimate for a long block has unit prefactor outside its exponential. A prefactor greater than one on every repeated block would accumulate.

At the critical exponent the normalized radius is controlled by

$$
 C\left(1+\log w+w^{-q/3}(1+\log M_0)\right).
$$

With $w=C'(1+\log M_0)^{3/(3+q)}$, the last term is $O(w)$ because $(3/(3+q))(1+q/3)=1$. Here $M_0=K_2\log(\mathrm e+r)$. This yields the asserted window after weakening the exponent to $\kappa$.

**Below the endpoint.** Use $u,p,b_0,q_G$ from page 1. Write $q_0=u/(1-u)$ and let $Q=q_G$ when $b_0\le u^2$, otherwise $Q=\min(q_G,up/(b_0-u^2))$. Then $Q>q_0$ and $\theta_*=b_0/(p+uQ)$. For any $\theta>\theta_*$ choose

$$
 \max\left(q_0,\frac{b_0/\theta-p}{u}\right)<q<Q .
$$

The minimum $\delta_s$ of $p+uz-b_0 z/u$ on $[q_0,q]$ is positive since the expression is affine and positive at both endpoints. A finite mesh of step $e$ with $(2b_0+u)e<\delta_s/2$ gives $b_0a_i-uq_{i-1}<p-\delta_s/2$. The switch sums can therefore absorb their logarithms. The capped last sum gives $O(M_0^{b_0/p}w^{-uq/p})$. Choosing $w=C'M_0^{b_0/(p+uq)}$ balances this with $O(w)$. No equality case at the infimum is inferred.

## 4. Constant order and failure tests

1. Fix the model parameters and target, choose the finite levels or mesh, then fix transport constants. The moving thermal powers vary with $w$ by the prescribed formulas. Their coefficients and admissible scale thresholds are set first.
2. Fix the spatial induction constants $A,B,D$ and then the threshold constants $K,K_1$. Since $\omega_i w^{a_i}=c$, the choice $c_1K\ge C_1+c^{-1}(\log D+\log(10C/\epsilon))$ pays for a new mark including the factor $D^{j+1}$. It is independent of the number of marks.
3. The global mark has rate zero. The endpoint finite mark with $q_0=0$ has rate one. Confusing them would allow exponential growth in time that a logarithmic cap cannot pay for. With $j\le\log_2 r$ and global power $c_{\rm th}$ choose $c_1 c_{\rm th}K_2\ge 5+\log_2 D$. The initial weighted error is then $O(r^{-4})$ or smaller. Fix the speed prefactor, then the final small time prefactor. All these choices precede $r$.
4. Test the projection identity with $P$ projecting on $(1,0)$ and $Q$ projecting on $(1,1)$. The sum $P+(I-Q)+Q(I-P)$ on $(1,0)$ overshoots by $(1/2,-1/2)$. Subtracting $(I-Q)P$ restores the identity. In the induction the static correction costs $w/T$ and $c_j-c_{j-1}=1/T$ pays for it.
5. For $X\ge1$, $1+\log X\le (1+1/(\mathrm e\kappa))X^\kappa$ for each $\kappa>0$, yet the left side diverges. This refutes the inference from all fixed positive powers to a bounded loss. It makes no claim of a counterexample to the spin-chain conjecture.

## 5. Scope of the checks

The [exact tests](checks/independent.py) inspect the algebra at 8,553 delay layers, seven endpoint targets and 2,004 subcritical parameter choices. Very deep meshes are sampled at boundaries and changes of formula. The tests include strict targets $10^{-15}$ above the infimum. The [regression tests](checks/regression.py) check 389 rows from five archived tables. These are safeguards against errors in formulas and implementation. The claims for arbitrary intervals, scales and exponents depend on the analytic proof. No external referee decision or Lean certification for Theorem 1 is implied.
