# Two elementary density lemmas for fixed integer templates

These lemmas concern the parameters of [PC-091312](problem.json). They do not require a limiting sorting law. Put $b=\log 2$.

## 1. Simultaneous approximation with a small modular phase

Fix $x>0$, $y\ge0$ and $H>0$. There are positive integers $p,q,j$, with $q$ arbitrarily large prime and $\gcd(p,q)=1$, such that along a sequence
$$
 x'=\frac{bq}{j}\longrightarrow x,\qquad
 y'=x'\frac pq\longrightarrow y,\qquad
 \kappa=\frac{(rj\bmod q)}q\longrightarrow0,\qquad
 H\kappa\longrightarrow0 ,
 \quad -pr\equiv1\pmod q .
$$
The residue is taken in $[0,q)$. The phase converges to zero from above even without reduction of its limit modulo one. The same construction works for prescribed $H=H_D>0$ varying arbitrarily with the approximation index $D$.

**Proof.** Put $\alpha=y/x$ and $\beta=b/x>0$. For a positive integer $D$ set
$$
 k=\lfloor D\alpha+\beta\rfloor+1,\qquad
 a_D=(k-\beta)/D,\qquad 0<a_D-\alpha\le1/D .
$$
Choose any prime $q>D^2(1+H_D)+2$. One of the two consecutive integers $\lceil q a_D\rceil,\lceil q a_D\rceil+1$ is not divisible by $q$. Choose it as $p$. Thus $p>0$, $0\le p/q-a_D<2/q$. Set $j=kq-Dp$. Then
$$
 \beta-2D/q<j/q\le\beta,\qquad
 rj\equiv D\pmod q .
$$
In particular $j>0$ for all large $D$, $p/q\to\alpha$ and $\kappa=D/q$. Hence $H_D\kappa<1/D$, as desired. This covers $\alpha=0$ and rational $\alpha$ without any recurrence hypothesis. The construction also gives $\gcd(j,q)=1$.

## 2. Approximation by triangular matrices after an integer change of rows

Let $u,d\in\mathbb R^2$ and $\det[u,d]=-1/x$ with $x>0$. There are matrices $S_m\in\mathrm{SL}_2(\mathbb Z)$, numbers $H_m\to+\infty$ and $0\le D_m<H_m$ such that
$$
 S_m^{-1}\begin{pmatrix}
 0&H_m\\
 1/(xH_m)&D_m
 \end{pmatrix}\ \longrightarrow\ [u,d].
$$
This holds in particular when $u_1/u_2$ is irrational.

**Proof.** First approximate $u$ by $u_m=t_m v_m$ with primitive integer columns $v_m=(P_m,Q_m)^{\mathsf T}$ and $t_m>0$ tending to zero. For irrational slope, round $mu$ coordinatewise to an integer column and divide it by the positive gcd $g_m$ of its entries to get $v_m$, taking $t_m=g_m/m$. These columns are defined for all large $m$. If their norms did not tend to infinity, a subsequence with constant primitive column would force $u$ to lie on a rational line. Thus $t_m=\|u_m\|/\|v_m\|\to0$. For a rational line, including the axes, write $u=\lambda v$ with $\lambda>0$ and $v$ primitive. Choose an integer $w$ with $\det[v,w]=1$. Then $v_m=mv+w$ is primitive by its determinant with $v$, and $t_m=\lambda/m$ works.

Set
$$
 d_m=\frac{d}{-x\det[u_m,d]}.
$$
The denominator tends to one. Thus $d_m\to d$ and already $\det[u_m,d_m]=-1/x$ in the original coordinates. Choose $S_m$ with first row $(Q_m,-P_m)$ and second row $(a_m,b_m)$ satisfying $a_mP_m+b_mQ_m=1$. Its determinant is one. The first column of $S_m[u_m,d_m]$ equals $(0,t_m)^{\mathsf T}$. The determinant forces the top right entry to be $H_m=1/(xt_m)$. Subtracting an integer multiple of row one from row two reduces the bottom right entry into $[0,H_m)$ without changing the first column. Call the resulting matrix of row operations $S_m$ again. Its inverse applied to the triangular matrix returns **exactly** $[u_m,d_m]$. No estimate on the potentially large inverse is needed.

### Combining the two approximations

At each fixed row change one may replace $x$ by a template value $x'$ from §1. Keeping $H_m,D_m$ fixed changes the inverse-transformed matrix only by
$$
 \frac{1/x'-1/x}{H_m}\, S_m^{-1}e_2e_1^{\mathsf T}
       =(x/x'-1)\,u_m e_1^{\mathsf T}.
$$
Here $e_i$ are the two coordinate vectors. In particular the error tends to zero for any $x'\to x$. Choosing the primes with $H_D=H_m$ and $D=m$ gives the phase control simultaneously. The index of these approximations is separate from bath size. Any bath-size limit requiring fixed integer parameters must first be taken for each fixed choice.
