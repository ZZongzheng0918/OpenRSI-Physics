# Deficit of the geometric time average and a variance criterion

Use $A(\tau)=L(x)$, $D(\tau,y)$, $E$, $E_A$, $r$, $\nu$ and the exact time conversion in [the global comparison, §2](domino7_global.md). For every admissible profile,
$$
        0\le1-\nu\le9\,\frac{\operatorname{Var}_\tau(\sqrt A)}{E A}.
                                                    \tag{8}
$$
Here the variance uses uniform $\tau$ time. Equality on the left holds exactly for constant profiles up to null sets. In particular, if the variance ratio on the right before multiplication by nine is at most $1/1800$, then $C[p]>0.975$ at every $r$, and
$$
       C[p]>1\qquad\text{for }r\le0.85\text{ or }r\ge1.11.
$$
This test requires no pointwise small-contrast hypothesis. It leaves the intermediate values of $r$ open.

## 1. An exact concavity deficit

Define
$$
 \psi(x)=x\int_x^\infty(1+s)^{-3}s^{-2}\,ds,\qquad
 f(x)=3\psi(x)+(1+x)\psi'(x)\qquad(x>0).
$$
Then $\psi(0+)=1$, $\psi-x\psi'=(1+x)^{-3}$,
$\psi''=3/[x(1+x)^4]$ and $f''=-3/[x^2(1+x)^4]$.
Differentiate $A\psi(D)$ and use $D_\tau=1+(2-A'/A)D-(1+2y)D_y$. Period averaging gives
$$
 0=E[A'(1+D)^{-3}+A(1+2D)\psi'(D)-A(1+2y)\partial_y\psi(D)].
$$
Integrate in $y$, integrating the last term by parts, and subtract the resulting expression for $E[A'I_3]$ from $E[A I_3]$. This gives
$$
             E[(A-A')I_3]=EA+\int_0^\infty E[A f(D)]\,dy .
$$
For any fixed profile $D$ is bounded above and below by positive multiples of $y$, and $D_y$ is bounded. At zero $\psi'=O(1+|\log x|)$, and at infinity $\psi=O(x^{-3})$, $\psi'=O(x^{-4})$. Thus the calculation on truncated intervals passes to the limit and is valid for piecewise smooth coefficients.

Setting $A$ constant gives $\int f(y)\,dy=-1/2$ on the positive half-line. Write $s=D/y$, so $E_A s=1$. With (6) of the global comparison we get
$$
  1-\nu=\int_0^\infty E_A G_y(s)\,dy,\qquad
  G_y(s)=f(y)-f(ys)+yf'(y)(s-1).
$$
The functions $G_y$ vanish to second order at one and $G_y''(s)=3/[s^2(1+ys)^4]>0$. Zero deficit forces $D=y$ everywhere by continuity. Differentiating in $y$ gives $A(\tau-\tfrac12\log(1+2y))=A(\tau)$, hence $A$ is constant. The equation for $A'$ gives the same for $p$.

## 2. Control by translated square roots

Since $A'/A\le1$ we have
$$
 s\ge s_0(y)=\frac1y\int_0^y(1+2v)^{-1/2}\,dv=\frac{2}{1+\sqrt{1+2y}}.
$$
For $s\le1$ integrate $G_y''$ twice using $u^{-2}\le1/(s_0u)$ between $s$ and 1. For $s\ge1$ instead bound $(1+yu)^{-4}$ by $(1+y)^{-4}$. This yields
$$
 G_y(s)\le
 \begin{cases}
  3(1-s+s\log s)/[s_0(1+ys_0)^4],&s\le1,\\
  3(s-1-\log s)/(1+y)^4,&s\ge1 .
 \end{cases}
$$
In each range its parenthesized numerator is at most $2(1-\sqrt s)^2$, by differentiation or $\log u\le u-1$. Consequently $G_y(s)\le g(y)(1-\sqrt s)^2$ for $g=6/[s_0(1+ys_0)^4]$.

Put $B=\sqrt A$. The function $R\mapsto (B-\sqrt R)^2$ is convex and $R=As$ is an average of $A$ at past times. Jensen followed by Tonelli and $v=(e^{2t}-1)/2$ gives
$$
 1-\nu\le\frac1{EA}\int_0^\infty K(t) E[(B(\tau)-B(\tau-t))^2]\,dt,
 \qquad K(t)=e^{2t}\int_{(e^{2t}-1)/2}^\infty g(y)\,\frac{dy}{y}.
$$
Substitute $y=u+u^2/2$ and then $q=1/(1+u)$ to find
$$
 K(t)=6e^{2t}\int_{e^t-1}^\infty\frac{du}{u(1+u)^3}
     =6\sum_{k=3}^\infty \frac{e^{-(k-2)t}}{k}.
$$
Its integral is $6\sum_{k\ge3}1/[k(k-2)]=9/2$. Its cosine transform at every real frequency is positive, as each exponential contributes $(k-2)/[(k-2)^2+\omega^2]$ before the positive weight. Expand $B-EB$ in Fourier series on the time circle. Parseval gives the covariance at lag $t$ as the sum of the squared Fourier moduli times their cosines. Absolute summability of these squared moduli permits integration against $K$. The integrated covariance is therefore nonnegative. Bounding the integrated squared difference by twice the mass of $K$ times the variance proves (8).

## 3. Exact scalar checks

Take $\nu_0=199/200$ under the stated variance restriction. By monotonicity in (1) of the global comparison, a strict lower bound on $C^2$ is
$$
 \frac{(\alpha+\beta r)^3}{\nu_0 r^2(3-2r)},\qquad
 \alpha=0.9614\nu_0,\qquad \beta=0.093-0.0675\nu_0.
$$
On $0<r<3/2$ its derivative has the sign of $(2\alpha+\beta)r-2\alpha$. The [rational calculation](domino8_check.py) checks the minimum and both endpoints, with [output here](domino8_check.txt). Run python -I -B domino8_check.py after the global comparison check.
