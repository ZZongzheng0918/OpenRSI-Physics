# Cross-check of the frequency and mode estimates

PC-90962, submission #9471 at commit `238ed994`. Equation references are local to the six notes on conformal transplantation, coupling, the reciprocal derivative, phase, mixtures and missing modes. The checks below address the stated partial ranges. They do not settle the remaining shape and frequency region.

## A direct derivation of (M2)

Use the normalization $[f]=\pi^{-1}\int_B f$, $v=v_0$, $q=-u_B'(1)$ and $u_B'=-qv_1$, as in (3) of the stability note. For $m=n-1$ let $\phi_n$ be the radial response at angular frequency $m$ to $nr^m v$, with zero Dirichlet data. Then
$$
 \phi_n=\tfrac12(r^n u_B'+qv_m)
       =\tfrac q2(v_m-r^n v_1).
$$
Indeed $u_B'$ solves the homogeneous mode-one equation. Applying
$-\partial_r^2-r^{-1}\partial_r+m^2/r^2+s$ to $r^n u_B'$ gives
$-2nr^{n-1}(u_B''+u_B'/r)=2nr^m v$. The boundary values cancel.
Green's identity with $v_m$ now yields
$$
 n\int_0^1 r^n v v_m\,dr=-\phi_n'(1)=\tfrac q2(n+D_1-D_m).
$$
For $n=2$ this gives $\int_0^1 r^2v v_1\,dr=q/2$. All pairings here are bilinear.

Put $J=(1-v^2)/s$, with its continuous value at zero. Since $J'=2v u_B'$, the coefficient of $p_n=n|a_n|^2$ in (M1)'s $Z_2$ is
$$
 \begin{aligned}
 &\int_0^1 2r(nr^{2n-2}-1)J\,dr+4\int_0^1r^n v\phi_n\,dr\\
 &\qquad=2q\int_0^1(r^n vv_m-r^2 vv_1)\,dr
 =-\frac{q^2}{n}(D_m-D_1).
 \end{aligned}
$$
This proves (M2) directly since $A=\pi q^2/Q_B$. No boundary differentiation of a family of domains is needed. Orthogonality gives the sum for a polynomial map. The quadratic form passes to the limit by $L^2$ convergence of the derivatives and boundedness of the disk resolvent.

## Counting resonances and controlling all higher indices

The bound in (M3) also follows by comparing $|\phi_n|$ with $r^m(1-r^2)/4$ in the unshifted radial equation. At a positive interior maximum of the difference, $\phi_n\ne0$ and
$(-\partial_r^2-r^{-1}\partial_r+m^2/r^2)|\phi_n|\le nr^m$ by differentiating the modulus and taking the real part. This contradicts the strict positivity of the potential there. At both endpoints the difference vanishes.

For $l=i+j-1$, the two signs in $2a[vM\Phi]$ give the weight $j/(i+j)$ on the ordered pair $(i,j)$, hence $1/2$ after symmetrization. In $[U\Phi^2]$, putting $U$ on index $l$ gives $l/8$ times the common radial integral $\int_0^1t^{l-1}(1-t)^2dt$. Putting it on the smaller indices adds $(i+j)/8$. This also holds at $i=j$, where the first placement has only one order in the square. Thus the constant $c_l$ in (M4) counts both the diagonal and off-diagonal pairs. The number of ordered pairs is $l-4$ for $l\ge5$. In particular the Cauchy–Schwarz bound there is finite since $c_l$ is bounded for fixed $\omega$ and $\sum p_l=\mu$. Absolute convergence justifies the regrouping.

For (G1) a common formula covers both support patterns. Write $i=m+1+pa$, $j=m+1+pb$ with $p\mid m$ and $a,b\ge0$. There are $a+b+1$ representations of $i+j$, equivalently $(l-(2m+1-p))/p$ representations of $l=i+j-1$. The sum of the minima of all four indices is
$$
 (a+b+1)(m+1)+pab=\frac{ij-(m+1)(m+1-p)}p,
$$
because $\sum_{c=0}^{a+b}\min(a,b,c,a+b-c)=ab$ by counting levels. This gives exactly the two quartic corrections in (G1), including the case of repeated indices.

For the triangular bound, $N=80$ or $90$. Rows $5\le l\le2N-1$ with $\max(3,l+1-N)\le i\le\lfloor(l+1)/2\rfloor$ enumerate each unordered pair once. The reserve for $l\le N$ uses both orders when $i\ne j$. All input reserves are already known since $j\le l-2$. For $l>N$ use the constant bound in (D7) for every pair, including those with both inputs at most $N$. The harmonic factor in (D9) can be replaced by its exact maximum
$$
 \frac{H_{N-1}-3/2}{(N+1)(N+2)}.
$$
Indeed $(H_{l-2}-3/2)/(l(l+1))$ decreases once $2(H_{l-2}-3/2)>l/(l-1)$, true at $l=7$ and thereafter. The script checks $H_{N-1}-1<6\log 2\le\log N$ using the first two terms of the positive series for $2\operatorname{arctanh}(1/3)$. For (I10) the signed weights are compared only after integration in the two inner variables. The split at $t=0.46$ gives $1.25t(3/4)>0.43$ there, and the small-$t$ allowance follows from $0.72(L+1)\le0.92L$ for $L\ge6$.

## Independent spectral checks and interval joins

The program uses only integer and rational arithmetic. For $x=w^2$ it computes $|H_j(iw)|^2$ from positive terms with initial value one and successive ratio
$$
 \frac{x}{16n(j+n)(j+2n)(j+2n-1)}.
$$
This follows from the squared-modulus recurrence in §3 of the stability note. After term 24 a geometric series bounds the remaining terms and its differentiated sum bounds their derivative. This checks the sign at $x=100$ in the coupling note and the endpoint margins for interpolation of $(x+33)|Q_B/\pi|^2$. The projection at angle $0.665$ uses $H_2\overline{H_0}/(8|H_0|^2)$. The degree 32 errors in each factor are below $10^{-40}$ and each factor is bounded by $e^{3.5}<40$, so subtracting $10^{-24}$ in the numerator suffices.

For (D3) and all 30 rows of (I2) the check uses endpoint values and a second derivative estimate. On $[a,b]$ the resolvent contributes at most $2/a^3$ to the bound. For a term $(c+pu+qu^2)e^{-u}$, $u=t\lambda$, an upper bound on the absolute second derivative is
$$
 t^2 e^{-ta}\bigl(|c-2p+2q|+tb|p-4q|+(tb)^2|q|\bigr).
$$
The smaller endpoint gap must exceed the sum of these bounds, including the torsion term, times $(b-a)^2/8$. Otherwise the interval is bisected. Beyond the finite cutoff each $u^j e^{-u}$ decreases for $u\ge65$, $j=0,1,2$. Exponentials are enclosed by a nested alternating series at $u/1024$ and ten outward-rounded squarings, or by $[0,10^{-24}]$ above 65. For the expectation in (D3) use $\pi<355/113$. Indeed, doubling the angle $\arctan(1/5)$ twice gives tangent $120/119$, and subtracting $\arctan(1/239)$ gives tangent one in the first quadrant. Thus $\pi=16\arctan(1/5)-4\arctan(1/239)$. The alternating series through powers 13 and 3, respectively, give a rational upper bound checked in the script.

The successive all-shape ranges meet at $29/4$ and $10$. The coupling and reciprocal-derivative grids have 88 and 128 closed cells of width $1/32$. At the second join, $r\ge1.06$ is already covered by the translated-hull estimate, $1.038\le r<1.06$ uses the spectral comparison, and $r<1.038$ uses (I4) and the corrected mode test. The spectral interpolation intervals are $[w^2,(w+1)^2]$ for $w=10,\dots,13$. The phase and missing-mode grids both start at $29/4$ and contain every listed integer cutoff through 49. Their 1,336 and 668 cells have respective interpolation costs $1/16384$ and $1/4096$. The last cell before a cutoff includes its right endpoint. The mixture table tests consecutive frequency bands, with decreasing admissible masses, so each row's mass also satisfies every previous row.

Run with Python 3.10 or newer, passing the submitted coefficient file.

```sh
python -I -B modes_check.py path/to/submission/inverse.json
```

The independent check covers 131 finite cells for (D3), 2,802 for (I2), both infinite spectral tails, 41 rectangles for (C6), all 3,081 and 3,916 unordered pairs in the two triangular tests, and additional scalar and counting checks. It complements the original Arb calculations for angular projections. The original six verifiers were also rerun with python-flint 0.9.0 and reproduced their recorded outputs.
