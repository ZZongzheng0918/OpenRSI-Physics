# Energy, translated windows and the free lattice

Work at $\beta=b_N$ in [PC-91299](problem.json) and write $d=\min(q_{i+1}-q_i)$. The ordered axial energy has Hessian at least the identity and diverges at collisions and at infinity. Thus its minimizer is unique and symmetric under reflection and reversal. Use $M=(7/2)\zeta(3)$, $n=Nd^3$, $H=d^{-3/4}$ and $\delta=M-b_Nd^3$. The free-lattice comparison below gives $\delta\ge0$. The axial equilibrium and the scalar factor $64/27$ used here come from [Zhang and Cui](https://github.com/DelicateNorman/ion-chain-escape/blob/9adea2ea7440351cfd4631133430c65842bb3ed8/proof.md).

Put $X=x/d$, $Y=y/d$, sorting by the actual axial coordinates and permitting ties, and $Q_i=q_i/d$. Write $D_{ik}=Q_{i+k}-Q_i\ge k$, $z_{ik}=X_{i+k}-X_i\ge0$, $v_{ik}=Y_{i+k}-Y_i$. For $D>0$ write
$$
 P_D(z,v)=(z^2+|v|^2)^{-1/2}-2/D+z/D^2,\qquad
 \Phi(t,s)=((1+t)^2+s)^{-1/2}-1+t+s/2 .
$$
Thus $P_D=\Phi(z/D-1,|v|^2/D^2)/D-|v|^2/(2D^3)$. Infinite costs at collisions always satisfy the inequalities. The exact pressure identity from axial equilibrium is
$$
 d(V_{b_N}-E_0)=\tfrac12d^3\|X-Q\|^2+\tfrac12(M-\delta)\|Y\|^2+
                     \sum_{i,k}^{\prime}P_{D_{ik}}(z_{ik},v_{ik}).        \tag{1}
$$
The prime means $k\ge1$ with both endpoints present.

## 1. Global scalar estimates

For all $t\ge-1$, $s\ge0$,
$$
        \Phi(t,s)\ge-\min\{\tfrac32s^2,\tfrac{37}{54}s\}.               \tag{2}
$$

For the linear bound put $z=1+t$ and $r^2=z^2+s$. At fixed $r>0$ the function $1/r-2+z+(32/27)(r^2-z^2)$ is concave in $0\le z\le r$. At $z=r$ it is nonnegative by AM–GM, and at $z=0$ it has minimum zero at $r=3/4$. For the quadratic bound set $z=1+t$ and minimize in $z\ge0$ at fixed $s$. At zero, multiplying $\Phi+1.5s^2$ by $u=\sqrt s$ gives $1-2u+u^3/2+3u^5/2$, positive on $[0,1]$ by the rational Bernstein check and increasing thereafter. At an interior minimum $r=\sqrt{z^2+s}$ satisfies $z=r^3$, $s=r^2-r^6$ and $3r^4\ge1$ by the second derivative test. Thus $3/4\le r\le1$. The polynomial
$$
      1-2r+r^4+(r^3-r^7)/2+\tfrac32(r^5-2r^9+r^{13})
$$
equals $r(\Phi+1.5s^2)$ there. After division by $(1-r)^2$ it is positive on $[3/4,1]$, also by [the rational check](unified9_aux.py). These exhaust the minima by growth at infinity.

Set $w_i=|Y_i|^2$ and $p=\max_i w_i$. For ranks $k\ge6$ bound the negative part of $\Phi/D$ in (1).

The total loss is at most
$$
                 \sum_i\min(.007 w_i^2,.05w_i).
$$
Indeed use $|\Delta Y|\le |Y_i|+|Y_j|$ before separating the endpoints. Specifically, with $a=12/k^5$, $b=2(37/54)/k^3$ and $u=|Y_i|\sqrt{a/b}$, $v=|Y_j|\sqrt{a/b}$, the edge cost is bounded by $b^2/a$ times
$$
 \min((u+v)^4/8,(u+v)^2/2)
  \le1.09\{\min(u^4,u^2)+\min(v^4,v^2)\}.
$$
Only $u\ge1\ge v$ needs checking up to reversal. For fixed $v$ the ratio to $u^2+v^4$ increases up to $u+v=2$ then decreases by differentiation. At the junction use $(2-v)^2+v^4>2/1.09$ by replacing $v^4$ with its tangent at $.83$. Count each site at most twice per rank. The bounds are $1.09(24)\sum_{k\ge6} k^{-5}<.007$ and $1.09(4)(37/54)\sum_{k\ge6} k^{-3}<.05$ by the rational sums with integral tails in uniform13_check.py. When $p<.25$, also $s<1/36$ at every such rank. Then the scalar estimate with $E=.203$ in [the stress proof](stress.md) bounds this loss by $16(.203)\sum_{k\ge6}k^{-5}W<.0009W$, since $|v_{ik}|^4\le8(w_i^2+w_{i+k}^2)$ and $W=\sum w_i^2$.

## 2. Reference window

For the edge weights $p_{ij}$, positive site fractions $f_i$ and matrix $G$ of [the window proof](unified9_window.md), each window at uniform reference $D_{ij}=j-i$ satisfies
$$
  \sum_{i<j}p_{ij}P_{D_{ij}}(z_{ij},Y_j-Y_i)+\tfrac12G[Y]\ \ge\
   h(U),\quad U=\sum_i f_i |Y_i|^2,\quad h(U)=\min(.13U^2,.055U).    \tag{4}
$$
Denote the left side by $H_{\rm win}$, using the actual reference lengths if these vary. Here the window subscripts denote **endpoints**, and $G[Y]$ is the sum of its quadratic forms over all transverse coordinates. We have $G\succeq 3.7\,\mathrm{diag}(f)$, $\sum f_i=1$, $\min f_i>.06$ and $\sum_{j-i=k}p_{ij}=1$ for each $1\le k\le5$.

## 3. Spectral budget at the alternating frequency

We claim
$$
 \sum_{\rm windows}G[Y]+\sum_{k\ge6,i}^{\prime}|v_{ik}|^2/D_{ik}^3
                         \ \le\ M\|Y\|^2 .                         \tag{6}
$$
Enlarge the tail using $D_{ik}\ge k$, include all differences of the zero extension, and use Parseval. The sum of translates of $G$ has multiplier
$$
 T_0-.007\,|1+e^{i\theta}|^2-.0045\,|1+e^{5i\theta}|^2,\qquad
 T_0=4(1+1/27+1/125),
$$
as verified by the explicit zero rank sums of its remaining corrections. With $u=\pi-\theta$ and $x=(1-\cos u)/2$, define
$$
 F(x)=M-2\sum_{k\ge1}(1-\cos(k\theta))/k^3 .
$$
We need
$$
 F(x)\ge2\sum_{k=1}^5\left[
   \frac{(-1)^{k+1}}{k^3}-.007{\bf1}_{k=1}-.0045{\bf1}_{k=5}
                    \right](1-\cos ku).                          \tag{7}
$$
There is equality at $x=0$, essential to the proof.

Using $1/k^3=\int_0^\infty t^2e^{-kt}dt/2$ and summing the geometric series gives
$$
 F(x)=2x\int_0^\infty
 \frac{t^2r(1-r^2)}{(1+r)^4}
 \frac{dt}{1-4rx/(1+r)^2},\qquad r=e^{-t}.
$$
Hence its power series in $x$ has positive coefficients, and truncation from below is valid on the entire unit interval by monotone convergence. Write $F=\sum_{k\ge1}a_kx^k$. Differentiating twice with respect to $u$ gives $\log4+\log(1-x)$ for $|u|<\pi$: the cosine series of the second derivative sums to $2\log(2\cos(u/2))$ by the logarithm series and converges uniformly on compact subintervals by Dirichlet's test. The chain rule gives $x(1-x)F''+(1-2x)F'/2$ for this derivative in terms of $x$. Thus
$$
 a_1=4\log2,\qquad
 a_{k+1}=\frac{k^2a_k-1/k}{(k+1)(k+1/2)}.
$$
Use the first twenty terms of $2\sum_{j\ge0}3^{-(2j+1)}/(2j+1)$ as a rational lower bound for $\log2$ and propagate the recurrence through degree 110. Subtract the right side of (7) using $\cos(ku)=T_k(1-2x)$, then divide by $x$. The [auxiliary checker](unified9_aux.py) verifies positivity of this polynomial on $[0,1]$ by exact Bernstein coefficients and recursive bisection. For a polynomial $\sum b_j x^j$ of degree $n$ the initial coefficients are $\sum_{j\le i} b_j\binom ij/\binom nj$, and bisection uses successive pair averaging. This proves (7) and (6).

The prime in (1) omits missing pairs. For any configuration extend $Y$ by zero to the integer line. Count all $N+5$ six-site translates meeting the chain. In a truncated translate keep the entire site matrix on the zero extension but only pressures of present edges. Each present edge of rank one to five is counted with total weight one. Thus (1) implies
$$
 d(V_{b_N}-E_0)\ge
 \sum_{\rm windows} H_{\rm win}
 +\sum_{k\ge6,i}'\Phi(t_{ik},s_{ik})/D_{ik}
 +\mathcal R-\tfrac12\delta\sum_i w_i,
$$
where $t=z/D-1$, $s=|\Delta Y|^2/D^2$. Here $\mathcal R$ is half the slack in (6) after the indicated enlargement of the quadratic tail. The omitted axial square is nonnegative.

Alternatively, without windows,
$$
 d(V_{b_N}-E_0)=\tfrac12d^3\|X-Q\|^2+
 \tfrac12\Gamma+\sum_{k\ge1,i}'\Phi(t_{ik},s_{ik})/D_{ik},\qquad
 \Gamma=b_Nd^3\sum_i w_i-\sum_{k\ge1,i}'|v_{ik}|^2/D_{ik}^3\ge0 .
$$
The last inequality is the definition of $b_N$ applied coordinate by coordinate. With $D_*=\sum|Y_i+Y_{i+1}|^2$ and $J=\sum(1-l_i^{-3})|Y_i-Y_{i+1}|^2$ for $l_i=Q_{i+1}-Q_i$ (infinite if missing), we have
$$
 \mathcal D:=\Gamma+\delta\sum_i w_i\ge .69D_*+J.
$$
Indeed the free multiplier $F(x)\ge4(\log2)x$ dominates $.69$ times the multiplier $4x$ of $D_*$. Restoring reference distances from the zero-extended free lattice adds nonnegative terms including $J$.
