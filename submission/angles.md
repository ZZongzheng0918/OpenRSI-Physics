# A common angular cover for all the heat projections

Zongzheng Zhang, Tsinghua University  
Final refinement in this research note for [PC-90962](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605)

**Theorem.** For a convex section of area $\pi$ write $r=P/(2\pi)$,
$d=r-1$, $k=\sqrt{\omega}$ and $x=k/r$. Each of the following
conditions suffices for strict comparison with the unit disk.
$$
\begin{array}{ll}
 r\ge1.055 & \text{at every frequency},\\
 r\ge1.030 & \omega\ge55,\\
 r\ge1.020 & 107\le\omega\le1156,\\
 kd\ge0.285 & \omega\le576 .
\end{array}
$$
The proof uses no hypotheses on regularity or angular frequencies.

## 1. Reusing a direction outside its original rectangle

Run [the heat verifier](verify_heat_extra.py) first, then
[the angular verifier](verify_angles.py) on the same
[integer rows](heat_extra.json). As proved in [the heat note](heat_extra.md),
the scalar part of each row is valid for all $y>0$. Its validity
does not refer to a particular frequency interval. Thus at each $x$
all 80 directions can be used at once.

In the notation of that note, consider the row with angle indices
$j,m$. It bounds the projection of $F=i\omega Q_\Omega/\pi$
onto the direction $\phi_i=2\arctan b_i$, $b_i=(j+m)/2048$.
Let $U_i$ be a simultaneous upper bound for this projection over a
frequency cell and $B_*$ a positive lower bound on the modulus for
the disk. Write $\arg F=2\arctan b$ with $0\le b\le1$ by the spectral
formula. The direction proves $|F|<B_*$ whenever
$$
          2B_*(b-b_i)^2 < B_*-U_i ,
$$
since $\cos(2\arctan b-2\arctan b_i)\ge1-2(b-b_i)^2$.
Indeed a failure would contradict the projection bound, as the
cosine is nonnegative on this angular range. Taking the union of
these intervals lets the angles of transition between the projections
vary with the frequency cell.

## 2. Exact bounds and coverage

Only $r\le1.06$ needs to be considered. On a cell
$x\in[\ell,h]$, let $z_-=p/h$, $z_+=p/\ell$, with $p$ equal to
the integer in the row divided by 100. For the four kernels
$L,J,G_0,G_1$ use the following upper bounds from (E1) of the heat note.
$$
\begin{aligned}
 L &: 1-2.25675 z_-+1.387 z_+^2,\\
 J &: -\tfrac12\max\{0,(z_-/1.06)^2-T(2z_+)-U(z_+)\},\\
 G_0 &: 1-1.128375 z_-+T(z_+),\\
 G_1 &: 1-2.25675 z_-+T(2z_+).
\end{aligned}
$$
Here the bounds refer to spectral averages. Use $h^2/6$ for the
average of $1/y$. With the constant and nonnegative weights in the
row this gives $U_i$. The verifier uses the same exponential
enclosures as before with upward rounding of each upper bound at
scale $10^{15}$. For the negative terms the positive quantities
being subtracted are rounded down. The disk lower bound at the
smallest allowed $k$ uses the same positive series truncated at 64
as in the heat note.

For precision, $D=10^{22}B_*$ and $u_i=10^{22}U_i$ are integers.
Use $H=2^{24}$. For $u_i<D$, take a closed interval centered at
$H b_i$ with integer radius
$$
     \left\lfloor\sqrt{
      \left\lfloor\frac{(D-u_i)H^2-1}{2D}\right\rfloor}\right\rfloor .
$$
This guarantees strict comparison throughout the interval for $Hb$,
including both endpoints. The verifier sorts the intervals and
requires them to cover the full real interval $[0,H]$. If the union
falls short, it splits the frequency cell with both children including
the splitting point. The [verification record](verify_angles-output.txt)
checks all of the following cases.
$$
\begin{array}{c|c}
 x & \text{lower bound required on } k\\ \hline
 {[3.5,7]} & \min(1.055x,x+0.27)\\
 {[7,10]} & \min(1.030x,x+0.27)\\
 {[10,24]} & \min(1.020x,x+0.27)\\
 {[24,34]} & 1.020x\\
 {[34,41]} & 1.030x
\end{array}
$$
Each lower bound is increasing, so its value at $\ell$ suffices.

To deduce the stated theorem we may take $\omega>14$ by
[the reciprocal-derivative result](inverse.md), hence $x>3.5$.
If $r\ge1.055$, the table applies up to $x=41$ and then
$kd=xr(r-1)>1.25$ by direct multiplication. Now take $r<1.055$.
For $\omega\ge55$ one has $x>7$, and for $r\ge1.030$ the same
argument applies since $41\cdot1.03\cdot0.03>1.25$.
Both uses of $1.25$ invoke [the exit-time estimate](tail.md).
It remains to consider $r<1.030$ when $\omega\ge55$.
Here $107\le\omega\le1156$ gives $10<x\le34$.
Finally $\omega\le576$ implies $x\le24$, and for $r<1.055$
the condition $kd\ge0.285$ gives $k-x=kd/r>0.27$.
This proves the four claims.
