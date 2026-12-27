# Multimode comparison from missing coefficients and rotational symmetry

## 6. No size condition for several classes

Here is a second application of the resonance calculation. We use covariance of a Riemann map under symmetries, a subordination bound from convexity and a count of the possible output modes. The resulting estimates allow arbitrarily many interacting harmonics and need no assumed upper bound on the size of their coefficients.

Suppose some Riemann map onto the section has the form
$$
 F(\zeta)=a_0+a\zeta+\sum_{j\in S}a_j\zeta^j,\quad
 S=\{j\ge m+1:j\equiv1\bmod p\},\qquad a>0 .
$$
We use $p=1$ (no congruence restriction) or $p=m$. For $p=m$, every section invariant under a rotation by $2\pi/m$ about some point qualifies. Take the map centered at the fixed point. Conjugation by the physical rotation induces a disk automorphism fixing zero, whose derivative forces the same rotation on the disk.

**Theorem.** The strict comparison for every nondisk holds from zero to the indicated upper frequency for all convex sections with the specified support.
$$
\begin{array}{cc|ccc}
m&p&\mu_*&\lambda&\omega_{\max}\\ \hline
3&3&0.226&0.0375&12\\
4&1&0.087&0.0245&17\\
4&4&0.087&0.0195&27\\
5&1&0.043&0.0165&31\\
5&5&0.043&0.0113&49\\
6&1&0.024&0.0115&49
\end{array}
$$
In particular the last row includes all rotational orders at least six, and maps with the indicated gap but no rotational symmetry. The shape need not be smooth. Throughout, area is $\pi$. We keep the notation of [Appendix A](conformal.md) and use $\mu=\sum j|a_j|^2=1-a^2$, $\nu=\sum |a_j|^2$. Here the center need not maximize conformal radius.

## 7. A bound from convexity

Write $f=F'/a$. Convexity gives $\operatorname{Re}(1+\zeta f'/f)>0$. Indeed apply Schwarz's lemma to the inverse image of the midpoint of $F(e^{ih}\zeta)$ and $F(e^{-ih}\zeta)$, viewed as a holomorphic self-map fixing zero. Its expansion
$$
 \zeta-\frac{h^2\zeta}2(1+\zeta f'/f)+O(h^4)
$$
first gives nonnegativity, then the harmonic minimum principle gives strictness. Define $\chi=1-f^{-m/2}$, with the branch fixed by $f(0)=1$. This has a zero of order at least $m$. We have $|\chi|<1$. Otherwise at a first contact $\zeta_0$ with the unit circle in the range, the number $l=\zeta_0\chi'(\zeta_0)/\chi(\zeta_0)$ is real by angular differentiation of the modulus and at least $m$ by Schwarz's lemma on the contact disk and radial differentiation from within. As $\chi(\zeta_0)\ne1$, the real part of $1+(2/m)l\chi/(1-\chi)$ is $1-l/m\le0$, a contradiction.

Now $|\chi(\zeta)|\le|\zeta|^m$. On a circle of radius $r<1$, the mean square of $f$ is at most that of $(1-r^m e^{i\theta})^{-2/m}$. To see this, majorize $|(1-w)^{-2/m}|^2$ by the harmonic extension of its boundary values on $|w|=r^m$ and compose with $\chi$. Integrate in $2r\,dr$ to obtain
$$
 \frac{\mu}{1-\mu}\le\sum_{j\ge1}\frac{c_j^2}{mj+1},\qquad
 c_0=1,\quad c_j=c_{j-1}(1-(1-2/m)/j).
$$
For $j>N$, summing the logarithmic bound gives $c_j\le c_N((N+1)/(j+1))^{1-2/m}$. Integral comparison therefore bounds the tail by $c_N^2(1+1/N)^2/(2(m-2))$. At $N=300$ this proves $\mu<\mu_*$ in each row, as checked in the script.

## 8. Costs of a restricted support

For an angle $\theta$ let $W=\operatorname{Re}(e^{i\theta/2}v)$ as in Appendix A. We only use $|W|\le1$ here. Set $p_n=n|a_n|^2$. With $A_n,C_n,B_0,L_n$ defined there, the estimate (C4) improves to
$$
\begin{aligned}
 E(WH)\le{}&(1-\mu)\sum_{n\in S} p_n A_n+\mu^2 B_0-2\mu\sum_{n\in S}p_n C_n\\
 &+\frac{\mu^2}{8p}-\gamma\nu^2
 +\frac{\nu}{2}\sqrt{\frac1p\sum_{l\in S}p_l(1-h/l)_+},\\
 (h,\gamma)={}&
 \begin{cases}
 (2m,m(m+1)/8)& p=1,\\
 (m+1,(m+1)/(8m))& p=m .
 \end{cases}
\end{aligned}                                                       \tag{G1}
$$
To see this, in (C5) apply the same nonnegative radial kernels and take absolute values of the two weights wherever necessary for the cubic and quartic terms. This remains valid for signed $W$. The quadratic pieces keep their exact signs.

For $p=1$ the sum of $\min(i,j,u,v)$ over $u+v=i+j$ in the allowed range is $ij-m(m+1)$, since the two excluded ends contribute $2(1+\dots+m)$. For $p=m$, write $i=1+mi'$, $j=1+mj'$ and likewise for $u,v$. The sum is now $i'+j'-1+mi'j'=(ij-m-1)/m$. Applying the same arithmetic-geometric mean inequality as in (C5) gives the quartic terms displayed in (G1). For the cubic term, there are $(l-2m)_+$ ordered pairs with $i+j-1=l$ if $p=1$. For $p=m$ there are $((l-1)/m-1)_+$ such pairs. Cauchy--Schwarz and $a\le1$ now yield (G1).

Put
$$
 D_*=\frac1{8p}+\frac{(1/(16p\lambda)-\gamma)_+}{(m+1)^2}.
$$
Completing the square in the square root of the sum in (G1), then using $\nu\le\mu/(m+1)$, bounds the entire second line of (G1) by $\mu^2 D_*+\lambda\sum_{l\in S}p_l(1-h/l)_+$. Thus (C1) and (C2) give the desired positive projection if for every $n\in S$
$$
 L_n-(1-\mu)A_n+2\mu C_n-\mu(B_0+D_*)-\lambda(1-h/n)_+>0.       \tag{G2}
$$
This test is affine in $\mu$, so we only need the endpoints $0$ and $\mu_*$.

## 9. Verification

We exclude a first equality of moduli using the two directions per frequency block of [the phase note](phase.md), fixed over each block. The low-frequency starting range is supplied by Appendix A. The verifier verify_gaps.py [verify_gaps.py](verify_gaps.py) takes the same blocks and polynomial degrees as the phase note and mesh $1/16$. It directly checks all allowed $n<240$ and uses the sufficient lower bound
$$
 L_\infty-\mu_*(B_0+D_*)-\lambda-
 \frac{((1+\mu_*)/2-h\lambda)_+}{240}
$$
for the remaining modes. This follows from $|L_n-L_\infty|\le1/(2(n+1))$, $A_n\le1/(2n(n+1))$, $|C_n|\le1/(4(n+1))$ and $B_0\ge0$.

For fixed angle, the $L_n$ second derivative is at most $1/4$ in absolute value, as in the phase note. Differentiating the product of two $W$ factors gives an absolute bound $2(1/4)^2+2/8=3/8$ times the corresponding positive kernel integrated at unit weights. The total bound on the second derivative of (G2) is thus at most
$$
 1/4+(3/8)(1/40+2/20+1/8)<1/2
$$
since $n\ge4$. This bound also holds for the tail expression. Hence linear interpolation costs at most $1/4096$. The same $10^{-10}$ series allowance as in the phase note suffices, since each factor $W$ changes by less than $10^{-18}$. In the implementation the row for $C_n$ applies $K_1(W,nt^{n-1}W)$ and $A_n=2nK_n[W]$. The first two rows give $L_\infty$ and $B_0$. The run log [verify_gaps-output.txt](verify_gaps-output.txt) records the coverage.

In particular, these assertions apply to the open interiors of regular polygons with the stated rotational orders after normalization of area. They do not assume any finite truncation of a polygon's conformal map.
