# Center certificate for the unrestricted domino comparison

This appendix proves a pointwise inequality for the seven-decimal storage coefficients displayed below. The four local coordinates are allowed to vary independently throughout the closed box
$$
 |h|\le0.08,\qquad |m|\le0.04,\qquad |i|\le0.03,\qquad |j|\le0.03.             \tag{C1}
$$
There is **no hypothesis** that the profile stays near equilibrium during the rest of the period.

## Coordinates and polynomials

Let $L=1+h$. For the moving profile $g$ in the coordinate $w=L-\int_y^x U(x,\xi)^{-2}d\xi$ put $E(t)=g(Lt)-2Lt+L^2t^2$. The coordinates $m,i,j$ are the integrals on $[0,1]$ of $E(t)$ against $1,1-2t,1-6t+6t^2$ respectively. In particular $j$ in (C1) is a shifted Legendre moment. For conversion from the raw normalized moments $A=J/L$, $B=4K/L^2$, $C=K_2/L^3$, write
$$
 m=A-L+L^2/3,\quad n=B/4-L/3+L^2/12,\quad
 o=C-L/6+L^2/30,\quad i=2n-m,\quad j=6o-6n+m .
$$
These identities follow by integrating against $1,1-t,(1-t)^2$.

Set $n=(m+i)/2$ and $o=(2m+3i+j)/6$. With dots denoting differentiation in time $dz=p(x)dx$, the input polynomials to the verification are
$$
\begin{aligned}
 J&=L^2-L^3/3+Lm,& K&=L^3/3-L^4/12+L^2n,\\
 u&=Lm-h^3/3,& v&=L^2 n-h Lm+h^4/4,\\
 \dot u&=L^2-4K,&
 \dot v&=-h L^2(3h^2-2h+1)/6+L^3(m-5o)+4h L^2 n .
\end{aligned}                                                       \tag{C2}
$$
Indeed $u=J-L+1/3$, $v=1/4+\int_0^L(1-w)(g-1)dw$. The transport equation $g_z-w(2L-w)g_w=-2(L-w)g$ and $g(L)=1$ give
$\dot v=(1-L)(L^2-4K)+L^2J-5K_2$ by integration by parts. This yields (C2).

Use $U=3u$, $V=6v$, with the corresponding scaled derivatives, and let
$$
 F=c_1 V^2+c_2 UV+c_3 U^2+c_4V^3+c_5UV^2+c_6U^2V+c_7U^3,
 \qquad T=3/4+c_8V+c_9U+c_{10}V^2+c_{11}UV+c_{12}U^2.
$$
The exact coefficients $c_0,\ldots,c_{12}$, in order, are

    0.0208924 0.0737903 -0.1727095 0.1316324 -0.2189177 0.8162816
    -0.9890485 0.3853301 0.2193209 -0.2683483 -0.5041876 1.0669909 -0.7105650

Define
$$
 q(t)=(2/3,\ 2/3-t,\ 2/3-3t+12t^2/5)^T,
 \qquad z_*=(m-h^2/3,\ i+h^2/6,\ j-h^2/30)^T,
 \qquad G_0=\int_0^1\frac{q(t)q(t)^T}{3-2t}\,dt.
$$
With $H_0=G_0^{-1}$, put
$$
\begin{aligned}
 R(H)&=c_0L^2(z_*^TH z_*-h^2/2),\\
 X&=2J(4KT-J\dot T),\\
 Z(H)&=\tfrac23\big[(3-2L)JT-\tfrac49\dot T+2K+L^2/2+\dot F-R(H)\big].
\end{aligned}                                                       \tag{C3}
$$

**Claim.** Throughout (C1), $X>0$ and $X-Z(H_0)^3\ge0$. Equality in the latter occurs precisely at $(h,m,i,j)=0$.

The quadratic term in (C3) is invariant under simultaneous changes of basis in $q,z_*$. In particular, with the raw basis $p_0(t)=(1,t,t^2)^T$ let
$$
 G_{\rm raw}=\int_0^1\frac{p_0(t)p_0(t)^T}{3-2t}dt,\quad
 z_{\rm raw}=\left(3A/2-1/2-L/2,\ 2(A-B/4)-1/2-L/3,\ 5(A-B/2+C)/2-1/2-L/4\right)^T .
$$
The triangular matrix with rows $(2/3,0,0),(2/3,-1,0),(2/3,-3,12/5)$ maps $p_0$ to $q$ and $z_{\rm raw}$ to $z_*$. Hence $z_*^T H_0 z_*=z_{\rm raw}^T G_{\rm raw}^{-1}z_{\rm raw}$ exactly.

For clarity, the quadratic term bounds the derivative of the transported-field storage. At a fixed past location $y$ let $b(w)=1/L(y)-1$. Then $b_z-w(2L-w)b_w=0$, and $b(L)=1/L-1$. Write $a(t)=L b(Lt)$. The Wronskian identity $g/w=1/L(y)+g_w/2$ gives $E(t)=h^2t^2+2t^2\int_t^1 a(r)dr/r^2$. Integration shows $z_*=\int_0^1 t q(t)a(t)dt$. If $B_0=\tfrac12\int_0^L[w^2 b(w)^2-(1-w)^2]dw$, integration by parts and completion of a square give
$$
 -c_0\dot B_0=c_0 L^2\left[\int_0^1 t^2(3-2t)a(t)^2dt-h^2/2\right]\ge R(H_0).
$$
All boundary terms at $w=0$ vanish by boundedness of $b$ at fixed profile. Thus, for $Y=WJ>0$, $D=J/\sqrt{Y}$, the storage
$S=(L-J)/2+3Y/4+(Y-4/9)(T-3/4)+F+c_0 B_0$
satisfies, using $\dot Y=(3-2L)J-4KY/J$,
$$
 D-\dot S-L^2\ge J/\sqrt{Y}+(4KT-J\dot T)Y/J-3 Z(H_0)/2
 \ge\tfrac32\big[X^{1/3}-Z(H_0)\big].
$$
The last step minimizes in $Y>0$. This explains the pointwise role of the claim.

## Rational Gram bound

For $j=0,\ldots,4$ replace $\int_0^1 t^j/(3-2t)dt$ by
$\sum_{k=0}^{99}2^k/[3^{k+1}(j+k+1)]$ rounded down to a multiple of $10^{-12}$. The omitted geometric tail is at most $(2/3)^{100}<10^{-12}$, so the absolute error per moment is below $2\cdot10^{-12}$. Each polynomial in $q$ has coefficient absolute sum below 7. Thus the error in each matrix entry is below $98\cdot10^{-12}$. Add $300\cdot10^{-12}I$ to the approximate matrix, giving $G\succeq G_0$ by the maximum absolute row-sum bound. The checker verifies positive pivots and computes $H=G^{-1}$ exactly. Inversion reverses this order, so $R(H)\le R(H_0)$ and $Z(H)\ge Z(H_0)$. Cubing preserves order at every real input. At the origin $z_*=0$, so both matrices give the same result.

## Exact finite certificate

Run the [standalone Python verifier](domino10_center.py) with the standard library.

    python -I -B domino10_center.py

The [output](domino10_center.txt) reports the exact coefficient test and the final subdivision count. The script expands $X$ and $Q=X-Z(H)^3$ in $h,m,i,j$ with rational coefficients, storing a common positive denominator per polynomial. Exponents are packed in base 64. The maximum total degree is at most 39 because $U,V$ have degrees at most 4, $\dot U,\dot V$ at most 5, $\dot F$ at most 13, $\dot T$ at most 9 and $Z(H)$ at most 13. The script verifies $X(0)=1$ and bounds the sum of the absolute values of all other monomials over (C1) by a number strictly below one.

Rescale the four variables of $Q$ by their positive radii in (C1), and denote the homogeneous parts in the resulting unit cube by $Q_d$. The checker verifies $Q_0=Q_1=0$. At every nonzero point write the rescaled coordinates as $s\theta$ with $0<s\le1$ and $\theta$ on one of the eight faces of $[-1,1]^4$. Let $E_*$ be the sum of the absolute coefficients of degrees above 8. Then
$$
 Q(s\theta)/s^2\ge\sum_{k=0}^6 s^k Q_{k+2}(\theta)-E_* .
$$
The degree-six Bernstein coefficients in $s$ on the right are
$$
 \sum_{k=0}^d\binom dk Q_{k+2}(\theta)/\binom6k - E_*,
 \qquad 0\le d\le6.
$$
The program checks every one of these seven polynomials on all eight faces. For each free coordinate it maps $[-1,1]$ to $[0,1]$ and converts to the degree-eight Bernstein basis by the binomial expansion of $(2t-1)^j$. The conversion formula for $t^l$ at index $k$ is $\binom kl/\binom8l$. The code multiplies by $8!$ per axis after clearing all rational denominators. It cycles the coordinate axes after every one-dimensional conversion, so the three passes transform the whole tensor.

Only a patch with every Bernstein coefficient strictly positive is accepted. For unresolved patches the code bisects the first axis by the de Casteljau midpoint rule, retaining a positive common scale $2^8$. It writes the right child in reverse order on that coordinate, which parametrizes the same half interval, and cycles the axes. Failed corner or depth tests cause rejection. All 197 final patches pass at depth at most 5. Nonnegativity and partition of unity of the Bernstein basis give strict positivity of $Q$ off the origin. At the origin $Q=0$, completing the proof on the entire closed box.

## Algebraic link to the exterior checker

The [symbolic cross-check](domino10_center_link.py) uses the [exterior root net](profile11_net.py) directly. Run it with Python 3.8 or later.

    python -I -B domino10_center_link.py

It computes the normalized raw moments from the exterior coordinates and composes the center polynomials by nested Horner evaluation. After substitution, $h$ is linear and $m,i,j$ have degrees at most two. The bounds on the intermediate total degrees above remain valid, because the explicit expressions (C2) still have degrees at most four for $u,v$ and five for their derivatives. Both exact polynomial differences have empty coefficient dictionaries, as recorded in the [output](domino10_center_link.txt). With the same rational Gram bound $H$ and the exterior polynomials $X_{\rm ext},Z_{\rm ext}$, the identities are
$$
 X=L^3 X_{\rm ext},\qquad X-Z(H)^3=L^3(X_{\rm ext}-Z_{\rm ext}^3).
$$
Since $L>0$, signs agree on the overlap.
