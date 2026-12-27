# PC-90962 · Proof supplement and reproduction guide

Zongzheng Zhang, Tsinghua University · 27 December 2026

[Submission #9471](https://github.com/OpenRSI-Foundation/physics-commons/issues/9471) · [Original materials](https://github.com/ZZongzheng0918/pc-90962-oscillatory-flow/tree/238ed994b23a60993e959be163ce2926d416cbeb) · [Public verification report](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/main/data/commons/p/4548.json)

The public report records three of seven claims verified, without naming the remaining claims. The following is my own grouping of the entire submitted result for review. It does not identify the checker’s internal items or change the official assessment. This supplement was prepared with OpenAI Codex, including separate AI review passes. The original materials and research trace are unchanged.

## Coverage by claim

Let $r=P/(2\pi)$ for a convex section of area $\pi$, $k=\sqrt\omega$ and $d=r-1$. In every row the disk is the unique maximizer up to translation. The seven rows are sufficient conditions. They do not cover all convex sections at all frequencies.

| Condition | Steps below | Further details |
|---|---|---|
| 1. $\omega\le14$ | 1–5 | [Direct mode identities and spectral checks](modes.md) and [preliminary perimeter reduction](heat.md) |
| 2. $r\ge1.055$ | 1–7 | [Heat bounds and all-angle tests](heat.md), including the tails below and above the table |
| 3. $kd\ge1.25$ | 1–3, 6 | [Exit-time estimate](heat.md), §3, including a possible terminal atom |
| 4. $\omega\le576$ and $kd\ge0.285$ | 1–5, 7 | $x=k/r\le24$ and $k-x=kd/r>0.27$ in the remaining case |
| 5. $\omega\ge55$ and $r\ge1.030$ | 1–7 | The switch at $x=7$ uses $7^2(1.055)^2<55$. Above 41 use row 3. |
| 6. $107\le\omega\le1156$ and $r\ge1.020$ | 1–7 | After row 5, $10<x\le34$, including the closed join at 24. |
| 7. Fourfold symmetry through 27, or rotational order at least five through 49 | 1–2, 8 | [Mode support counts and tails](modes.md) and the original phase and missing-mode tests |

The [rational checker](modes_check.py) verifies the spectral rows of (D3) and (I2) by endpoint interpolation on 131 and 2,802 cells and by analytic bounds at infinity. It also checks scalar inequalities and triangular counts. The [Arb checker](heat_check.py) reuses the 226 submitted spectral rows but discards their frequency assignments. It bounds them on 537,115 closed log-spectral cells plus both tails, reconstructs the phase cover on 1,527 cells (915 in the final table) and repeats the exit estimate on 4,200 cells. These counts differ from the original partitions quoted below. The new checks complement the original mode enclosures, including their analytic infinite tails.

## One proof of the final ranges

This section reproduces the consolidated proof from the issue, with the normalization above and links pinned to the original revision. For the new derivations see [modes.md](modes.md) and [heat.md](heat.md). The overlap with [#9437](https://github.com/OpenRSI-Foundation/physics-commons/issues/9437) concerns the qualitative stability results. No priority is claimed for that overlap.

**Consolidated proof of the reported ranges.** All lemma and program links below refer to the submitted revision `238ed994`. The bounds $1.17$ and $2.45$ in Theorem 3 are intermediate estimates. Here is how the final constants in **Result** follow, including all transitions. No existential near-disk or high-frequency threshold is needed for this argument.

**1. Two comparison tests.** Fix a bounded open convex section of area $\pi$. Write $q=Q_\Omega/\pi$, where $Q_\Omega$ is the integral of the zero-trace solution of $(-\Delta+i\omega)u=1$. For $\omega>0$ set $x=k/r$ and $F=i\omega q$. Under the probability law assigning an orthonormal Dirichlet mode of eigenvalue $\lambda$ weight $|\int_\Omega\varphi|^2/\pi$, we have

$$
q=\mathbb E(\lambda+i\omega)^{-1},\qquad F=\mathbb E\frac{1+iy}{1+y^2},\qquad y=\lambda/k^2.
$$

Thus $\arg F\in[0,\pi/2]$. Write $B(k)=|F_{\rm disk}(k)|$, increasing by the positive disk series in [§10](https://github.com/ZZongzheng0918/pc-90962-oscillatory-flow/blob/238ed994b23a60993e959be163ce2926d416cbeb/submission/global.md). An upper bound on every possible projection along the phase of $F$ gives an upper bound on its modulus. Below, each heat certificate majorizes a scalar projection for **all** $y>0$ by a constant and nonnegative multiples of kernels whose spectral averages are bounded. The node tests include interpolation errors and both spectral tails.

For the second test let $\theta_U=-\arg Q_U$ and $D_\theta=\operatorname{Re}(e^{i\theta}(q_B-q))$, with $q_B=Q_B/\pi$. At equality of moduli the projection $D_\theta$ vanishes at $\theta=(\theta_B+\theta_\Omega)/2$. Positivity at the two ends of an angular interval of length less than $\pi$ containing this midpoint excludes equality, by positive linear combination. The resolvent is continuous in frequency, so starting from a strict comparison it suffices to exclude equality up to the next endpoint.

**2. Base interval.** Normalize a Riemann map $f=a_0+a\zeta+\sum_{n\ge3}a_n\zeta^n$ at a point of maximum conformal radius. Its quadratic coefficient vanishes by stationarity. Put $p_n=n|a_n|^2$ and $\mu=\sum p_n=1-a^2>0$ for a nondisk. Let $\mathcal T=Q_\Omega(0)/\pi$. The torsion estimate (C6) in [Appendix A](https://github.com/ZZongzheng0918/pc-90962-oscillatory-flow/blob/238ed994b23a60993e959be163ce2926d416cbeb/submission/conformal.md) starts the comparison strictly at zero. At a first equality through $29/4$, the shifted energy tests at $0,25$ give $\mathcal T>0.10635$, hence $\mu<0.267$ by (C7). The projected resolvent identity (C1) and energy estimate (C2) reduce positivity to (C9)–(C10) at the directions (C8). The coefficient tests are affine in $\mu$. The [base certificate](https://github.com/ZZongzheng0918/pc-90962-oscillatory-flow/blob/238ed994b23a60993e959be163ce2926d416cbeb/submission/verify_conformal-output.txt) checks both endpoints on 234 closed frequency intervals, with orders $3$ through $95$ explicit and $n\ge96$ bounded analytically. This contradicts equality.

**3. Initial perimeter cutoff, used before extending the base interval.** The estimates in [§§9–11](https://github.com/ZZongzheng0918/pc-90962-oscillatory-flow/blob/238ed994b23a60993e959be163ce2926d416cbeb/submission/global.md) give strict comparison for $r\ge1.17$ or $kd\ge2.45$. The heat content is the mean normalized area of translations fitting a scaled Brownian hull in the section. This gives (18)–(20), including a curvature bound for heat content as a function of the square root of time. In particular, with $u=p^2 y$ and $z=p/x$, $\mathbb E e^{-u}\le1-2.25675z+1.387z^2$. Successive refinements retain the hull area up to extinction and translate the hull by half the endpoint displacement. The scalar certificates combine these bounds with $\mathbb E(1/y)\le x^2/6$. In fact (21) gives $|F|<B(\min(1.17x,x+2))$ for $1\le x\le36$. If $r<1.17$ and $kd\ge2.45$, then $k-x=kd/r>2$. Section 11 treats both exterior ranges. We lower the perimeter threshold in two steps.

- For $1.12\le r\le1.17$, [§12](https://github.com/ZZongzheng0918/pc-90962-oscillatory-flow/blob/238ed994b23a60993e959be163ce2926d416cbeb/submission/curvature.md) covers $2.25\le x\le17$. Below this, $\omega<(2.25\cdot1.17)^2<29/4$. Above it, $k\ge1.12x\ge x+2$ up to $x=36$, then the large-$x$ estimate in §11 applies.
- For $1.06\le r\le1.12$, the [translated-hull bounds (E1)](https://github.com/ZZongzheng0918/pc-90962-oscillatory-flow/blob/238ed994b23a60993e959be163ce2926d416cbeb/submission/heat_extra.md) cover $2.4\le x\le40$. Below this, $\omega<(2.4\cdot1.12)^2<29/4$. Above it, $kd=xr(r-1)>40\cdot1.06\cdot0.06>2.45$.

The three checks use [85](https://github.com/ZZongzheng0918/pc-90962-oscillatory-flow/blob/238ed994b23a60993e959be163ce2926d416cbeb/submission/verify_stronger-output.txt), [61](https://github.com/ZZongzheng0918/pc-90962-oscillatory-flow/blob/238ed994b23a60993e959be163ce2926d416cbeb/submission/verify_curvature-output.txt) and [80](https://github.com/ZZongzheng0918/pc-90962-oscillatory-flow/blob/238ed994b23a60993e959be163ce2926d416cbeb/submission/verify_heat_extra-output.txt) rectangles respectively. Thus **$r\ge1.06$ is already covered** without using any of the following refinements.

**4. Arbitrary sections through 10.** Assume $r<1.06$. For $\mathcal T\le0.1064$, (D1) gives $\lambda_1^2>39.22$. Symmetrizing the squared spectral average with independent draws $\lambda,\gamma$ gives

$$
|q|^2=\mathbb E\frac{2\lambda}{(\lambda+\gamma)(\lambda^2+\omega^2)} .
$$

Hence $(39.22+\omega^2)|q|^2$ increases, while its disk counterpart decreases through 10 by [§2 of the coupling proof](https://github.com/ZZongzheng0918/pc-90962-oscillatory-flow/blob/238ed994b23a60993e959be163ce2926d416cbeb/submission/coupling.md). At 10 a challenger must have projection greater than $0.06355$ by (D2), whereas the expectation of the spectral majorant (D3) is less than $0.06350$. This excludes the whole interval.

For $\mathcal T>0.1064$, (C7) gives $\mu<0.267$. On $[29/4,10]$ the bound (D4)–(D6) on $D_\theta$ has diagonal gains $h_np_n$, quartic costs $q_{mn}p_mp_n$ and cubic costs $\sqrt{1-\mu}\,g_{mn}\sqrt{p_mp_np_l}$, where $l=m+n-1$. Put

$$
d_{mn}=(h_m+h_n-b_m-b_n)/2-\mu q_{mn}-10^{-6}.
$$

For positive $d_{mn}$, Young's inequality bounds the cubic cost by $d_{mn}p_mp_n/\mu+\mu(1-\mu)g_{mn}^2p_l/(4d_{mn})$. Choose $b_l$ to dominate the sum of the second coefficients over ordered pairs with this output. This is triangular since $m,n\le l-2$. Summing gives $D_\theta\ge10^{-6}\mu$ at both bounding angles. The [coupling check](https://github.com/ZZongzheng0918/pc-90962-oscillatory-flow/blob/238ed994b23a60993e959be163ce2926d416cbeb/submission/verify_coupling-output.txt) uses 16 subintervals in $\mu$, (D8) through $l=80$, and $b_l=1/250$ thereafter by (D9).

**5. Arbitrary sections from 10 to 14.** For $1.038\le r<1.06$, the five directions in [the reciprocal-derivative proof, (I1)](https://github.com/ZZongzheng0918/pc-90962-oscillatory-flow/blob/238ed994b23a60993e959be163ce2926d416cbeb/submission/inverse.md) give $|q|<0.9988|q_B|$ at each integer $w=10,\ldots,14$. With $X=\omega^2$, the second derivative of $(X+33)|q|^2$ lies in $[-8/(27(X+33)^2),0]$ by the preceding spectral identity. For the difference from the disk, the interpolation cost on $[w^2,(w+1)^2]$ is at most $(2w+1)^2/(27(w^2+33)^2)$, smaller than the endpoint margins.

For $r<1.038$, the coefficient variance identity for $\sqrt{f'}$ and (I4) give $\mu<0.154$. At equality (I3) gives $\theta_\Omega>\theta_B-0.085$. In (I5) take

$$
\psi=-\frac{(1-|\zeta|^2)^2}{40}\operatorname{Re}(1-a/f').
$$

The factor $|f'|^2$ clears the denominator by (I6), preserving the same output index $l=m+n-1$. Estimate (I10) accounts for possibly signed weights on $|\zeta|^2\le0.46$. The [corrected projection check](https://github.com/ZZongzheng0918/pc-90962-oscillatory-flow/blob/238ed994b23a60993e959be163ce2926d416cbeb/submission/verify_inverse-output.txt) repeats (D8) with 32 subintervals in $\mu$, cutoff 90 and the infinite tail. It gives $D_\theta\ge10^{-6}\mu$ at both bounding angles. This finishes the first claim without an assumption on symmetry.

**6. The exit-time bound for $kd\ge1.25$.** By step 3 take $r<1.06$, hence $k\ge125/6$. For wall distance $h$, use the probability measure $(-\Delta h)/P$ and write $t=kh/\sqrt2$, $L=x/\sqrt2$, $T=k\,\mathrm{inradius}(\Omega)/\sqrt2$. Then $T>10$, $T/L>0.74$ and $\mathbb Et=L/2$. Concavity of the inner perimeter makes this law a mixture of uniforms on $[a,T]$, allowing an atom at $T$. The [exit projection (T1)–(T2)](https://github.com/ZZongzheng0918/pc-90962-oscillatory-flow/blob/238ed994b23a60993e959be163ce2926d416cbeb/submission/tail.md) uses a supporting-line hitting time and a circular average to majorize the projected remainder by $g(t)$. For $a\le T-1$ its integral from $a$ to $T$ is at most $0.462(1-a/T)^2$. On the remaining short intervals use $g\le e^{1-T}$. Since the mixing mean of $a$ is $L-T$, this yields

$$
L\mathbb Eg\le0.462\,L(2T-L)/T^2+Le^{1-T}<0.464 .
$$

The [exit certificate](https://github.com/ZZongzheng0918/pc-90962-oscillatory-flow/blob/238ed994b23a60993e959be163ce2926d416cbeb/submission/verify_tail-output.txt) includes the disk remainder. Consequently

$$
|F|\le1-\sqrt2/x+(1.078+2\sqrt2\cdot0.464)/x^2,\qquad
B(k)\ge1-\sqrt2/k+0.94/k^2 .
$$

The disk wins since $1.06^2(1.078+2\sqrt2\cdot0.464)-0.94<5\sqrt2/4\le\sqrt2\,kd$.

**7. Final perimeter and joint bounds.** We can assume $\omega>14$ and $r<1.06$, so $x>3.5$. Reuse the 80 spectral inequalities of (E1) on each new frequency cell. Each scalar inequality holds for every positive spectral argument. Its projected upper bound $U_i$ is recomputed on the new cell. If $\arg F=2\arctan b$, the direction $2\arctan b_i$ excludes $|F|\ge B_*$ whenever $2B_*(b-b_i)^2<B_*-U_i$, where $B_*$ is the cell's disk lower bound. This follows from the cosine inequality in [the angular proof](https://github.com/ZZongzheng0918/pc-90962-oscillatory-flow/blob/238ed994b23a60993e959be163ce2926d416cbeb/submission/angles.md). The [983 accepted cells](https://github.com/ZZongzheng0918/pc-90962-oscillatory-flow/blob/238ed994b23a60993e959be163ce2926d416cbeb/submission/verify_angles-output.txt) cover the **entire real interval** $0\le b\le1$ by unions of closed intervals strictly inside these inequalities. They give the following sufficient lower bounds on $k$.

| Range of $x$ | Sufficient lower bound on $k$ | Cells |
|---|---|---:|
| $[3.5,7]$ | $\min(1.055x,x+0.27)$ | 205 |
| $[7,10]$ | $\min(1.030x,x+0.27)$ | 169 |
| $[10,24]$ | $\min(1.020x,x+0.27)$ | 418 |
| $[24,34]$ | $1.020x$ | 159 |
| $[34,41]$ | $1.030x$ | 32 |

- If $r\ge1.055$, the table applies through 41. Beyond 41, $kd=xr(r-1)>1.25$.
- Now let $r<1.055$. For $\omega\ge55$ one has $x>7$. If $r\ge1.030$, the table applies through 41 and $41\cdot1.030\cdot0.030>1.25$ handles the rest by step 6.
- For $107\le\omega\le1156$ it remains to consider $1.020\le r<1.030$. Then $10<x\le34$, so the third and fourth rows apply.
- For $\omega\le576$ and $kd\ge0.285$ we have $x\le24$ and $k-x=kd/r>0.27$ for $r<1.055$. The first three rows suffice.

**8. Rotational classes.** Normalize the map at the rotation center. Order $m$ forces $f(e^{2\pi i/m}\zeta)=e^{2\pi i/m}f(\zeta)$ by conjugating the rotation to the disk. Thus nonlinear degrees are $1$ modulo $m$. In [the missing-mode proof](https://github.com/ZZongzheng0918/pc-90962-oscillatory-flow/blob/238ed994b23a60993e959be163ce2926d416cbeb/submission/gaps.md), convexity gives $|1-(f'/a)^{-m/2}|\le|\zeta|^m$ when the first nonlinear degree is at least $m+1$. Integrating the resulting subordination bound gives $\mu<\mu_*$ in the rows below. The projection bound (G2) is affine in $\mu$ and only requires its two endpoints. Starting from step 2, use [the two phase directions](https://github.com/ZZongzheng0918/pc-90962-oscillatory-flow/blob/238ed994b23a60993e959be163ce2926d416cbeb/submission/phase.md) to exclude a first equality.

| Symmetry | Row $(m,p)$ in (G2) | $\mu_*$ | $\lambda$ in (G2) | Through $\omega$ |
|---|---|---|---|---|
| Fourfold | $(4,4)$ | 0.087 | 0.0195 | 27 |
| Fivefold | $(5,5)$ | 0.043 | 0.0113 | 49 |
| Order at least six | $(6,1)$ | 0.024 | 0.0115 | 49 |

The last row uses only the absence of degrees 2 through 6. It requires no fivefold symmetry. The [verification](https://github.com/ZZongzheng0918/pc-90962-oscillatory-flow/blob/238ed994b23a60993e959be163ce2926d416cbeb/submission/verify_gaps-output.txt) includes 668 frequency intervals and an analytic tail for $n\ge240$. All stated frequency endpoints are included. Translation preserves the response, giving exactly the stated equality cases.

The [root replay](https://github.com/ZZongzheng0918/pc-90962-oscillatory-flow/blob/238ed994b23a60993e959be163ce2926d416cbeb/replay.py) checks the file hashes and compares all 13 deterministic outputs. The argument above explains the coverage deduced from those checks. It makes no assertion of a complete solution outside the listed classes.

## Reproduction

From the root of this revision with CPython 3.12.14 and a fresh virtual environment, run

~~~sh
python -m pip install -r requirements.txt
python -I -B audit-dec27/run.py
~~~

The driver checks the supplement manifest, runs the original `replay.py` (including its original hash checks) and compares all three transcripts with the files in this directory. Keep assertions enabled. For separate runs use

~~~sh
python -I -B replay.py
python -I -B audit-dec27/heat_check.py
python -I -B audit-dec27/modes_check.py
~~~

[Original output](original-output.txt) · [heat checks](heat-output.txt) · [modes checks](modes-output.txt) · [Supplement hashes](SHA256SUMS)

The full replay uses python-flint 0.9.0. The modes script requires only the standard library. The two supplementary scripts use the original hashed coefficients and do not import the submitted verification programs. Successful replay verifies the specified numerical or algebraic steps. The written arguments about operators, limiting processes and infinite-dimensional admissibility still require mathematical review. No proof assistant was used.

Text and results are under CC BY 4.0. Code is under Apache-2.0.
