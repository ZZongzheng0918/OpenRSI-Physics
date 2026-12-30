# Spectral majorant and trace reduction for the 12 by 12 square torus

This appendix for [PC-91370](../problem.json) derives the polynomial whose nonnegativity suffices at side 12. The spectral pairing follows [Qiwei Zhang's plane comparison, §1](https://github.com/wildfew/square-lattice-flux/blob/49819e9a358c808b685ae2ab2a181737b80f5c7f/research/global-sos.md). We adapt the [eight-step residual polynomial, §1](https://github.com/wildfew/square-lattice-flux/blob/49819e9a358c808b685ae2ab2a181737b80f5c7f/research/quarter-ratio.md) to the three energy levels of the finite torus. The scalar certificate and the nonnegativity of the resulting trace polynomial are separate steps.

## 1. Scalar inequality

Take $1.7558798\le a\le1.7558800$. The trace comparison uses the exact upper endpoint $a=43897/25000$. Every terminating decimal in this appendix is rational. For $8\le z\le16$ put

$$
 t=\sqrt z,\qquad s=\sqrt{4+t},\qquad S(z)=(s-a)/4,\qquad
 c(z)=\frac1{16ts}=S'(z),\qquad b(z)=\frac{c(z)-S(z)/(2z)}{t}.
$$

Let $I f$ denote quadratic interpolation in $z$ at $10,13,16$. Set $F=(z-10)(z-13)(z-16)$ and define

$$
\begin{aligned}
 d_0&=(c(10)-(I S)'(10))/18,\qquad
 d_3=-(c(13)-(I S)'(13))/9,\\
 P&=I S+F\,[d_0+(z-10)(d_3-d_0)/3],\\
 C&=I c-0.731\cdot10^{-6} F,\qquad
 B=I b+0.7525\cdot10^{-6} F .
\end{aligned}
$$

Thus $P$ agrees with $S$ at the three nodes and has matching first derivatives at $10,13$. For $-4\le q\le12$ put $u=(q-4)/8$, $v=(z-12)/4$, $r=q^2-z$ and

$$
\begin{aligned}
 10^6\lambda(q,z)
   &=32.845+86.92u-125.49u^2+72.73u^3-18.13u^4\\
   &\quad+(-45.41-30.78u+31.34u^2)v+34.68v^2.
\end{aligned}
$$

Choose $\rho(z)=.043,.68,.79,.85,.88$ on the five successive intervals whose endpoints are $8,12.18,12.88,13.1,13.26,16$. Either value at an interior breakpoint suffices.

**Lemma.** Throughout the stated ranges of $a,q,z$,

$$
 g(q):=\frac12(\sqrt{4+q}-a)_+
 \ \le\ P+(C+Bq)r+\lambda(q,z)r^2+\frac q t [S+\rho(P-S)]. \tag{1}
$$

Equality occurs exactly at $z\in\{10,13,16\}$ and $q=\pm\sqrt z$. We prove the lemma in Section 4.

## 2. From a scalar bound to a polynomial trace

Write $H$ for the nearest-neighbor hopping matrix in the question and $A_x,A_y$ for the positive coordinate shifts with their bond phases. We reserve $T$ for the four straight hops of length four. Put

$$
 \begin{aligned}
 H&=A_x+A_x^{-1}+A_y+A_y^{-1},\qquad K=H^2-4I,\\
 T&=A_x^4+A_x^{-4}+A_y^4+A_y^{-4},\qquad D=12I+T,\qquad
 \tau=\operatorname{Tr}/144.
 \end{aligned}
$$

Both shifts are unitary, giving $\|H\|,\|T\|\le4$. Hence $K,D$ have spectra in $[-4,12],[8,16]$, respectively. Let $E$ denote the sum of the lowest 36 eigenvalues of $H$. Each selected eigenvalue $e$ satisfies $e\ge -a-(-e-a)_+$. Summing and then including all nonnegative terms in the subtracted sum gives

$$
 E/144\ge -a/4-\tau(-H-aI)_+=-a/4-\tau g(K). \tag{2}
$$

The last equality uses bipartiteness. Multiplication by $(-1)^{x+y}$ conjugates $H$ to $-H$, so the trace of $(-H-aI)_+$ is half that of $(|H|-aI)_+$. The inequality in (2) is tight if exactly 36 eigenvalues lie below $-a$.

Let $v_i,w_j$ be orthonormal eigenbases of $K,D$, with eigenvalues $q_i,z_j$. Average (1) over $(i,j)$ with weights $|\langle v_i,w_j\rangle|^2/144$. A product $f(q)h(z)$ averages to $\tau(f(K)h(D))$ by spectral expansion. For any $h$ on the spectrum of $D$ we have $\tau(K h(D))=0$. Indeed $D$ preserves each residue class of both coordinates modulo four. The same holds for $h(D)$ by interpolation on a finite spectrum. The matrix $K$ has zero entries between sites of the same residue class, since a two-step walk returning to that class must backtrack and the diagonal $4I$ was subtracted. Thus both the last term of (1) and $-Bqz$ vanish upon averaging.

Define $\overline S=(4S(10)+4S(13)+S(16))/9$ and introduce a scalar variable $w=z-12$. The target polynomial, in units of $10^{-6}$, is

$$
 p(q,w)=10^6\left[\overline S-P(z)-C(z)(q^2-z)
     -B(z)q^3-\lambda(q,z)(q^2-z)^2\right],\qquad z=12+w. \tag{3}
$$

For $p=\sum p_{ij}q^iw^j$ use only the ordered trace $\mathcal P=\sum p_{ij}\tau(K^i T^j)$. This order follows from the two eigenbases and does not assume $K$ commutes with $T$. Equivalently, if $R=K^2-D$, the average of $u^iv^jr^2$ is $\tau(((K-4I)/8)^i R (T/4)^j R)$ since $\langle v_i,Rw_j\rangle=(q_i^2-z_j)\langle v_i,w_j\rangle$. Combining (1) and (2) gives

$$
 E/144\ \ge\ -a/4-\overline S+10^{-6}\mathcal P . \tag{4}
$$

Thus $\mathcal P\ge0$ for all phases would suffice once the first two terms on the right are attained.

## 3. Saturation at a uniform field

Choose rightward hopping $1$ and upward hopping $i^x$. Every counterclockwise plaquette has product $i$. The two cycle products are $1$, and $A_xA_y=iA_yA_x$. For completeness let $X=A_x^2+A_x^{-2}$, $Y=A_y^2+A_y^{-2}$. Then

$$
 K=X+Y+Z,\qquad Z=\sum_{e,f=\pm1}(1+i^{-ef})A_x^e A_y^f.
$$

Here $X$ commutes with $Y$ and each anticommutes with $Z$. In $Z^2$ the product of the summands with signs $(e,f),(g,h)$ contributes coefficient $(1+i^{-ef})(1+i^{-gh})i^{-fg}$ at $(e+g,f+h)$. Equal pairs contribute $-2$ at $(2e,2f)$, opposite pairs contribute $2$ each at zero, and the terms with just one sign reversed cancel in pairs. Hence $Z^2=8I-2XY$ and $K^2=X^2+Y^2+8I=12I+T=D$.

On each of the sixteen residue classes, the four-step shifts are ordinary translations on a $3\times3$ torus. In each direction the sum of a shift and its inverse has eigenvalues $2,-1,-1$. The resulting eigenvalues $z=10,13,16$ of $D$ have multiplicities $64,64,16$. On the $z$-eigenspace, $K$ has eigenvalues $\pm\sqrt z$ in equal numbers because the trace of $K$ against its projection is zero by the residue argument. The positive sign gives $H$-levels $\pm\sqrt{4+\sqrt z}$ with equal multiplicities by bipartiteness. Each negative level in this group lies below $-a$. The other group has absolute energies at most $\sqrt{4-\sqrt{10}}<a$. Thus there are exactly $16+16+4=36$ levels below $-a$, giving equality in (2).

Since $D=K^2$, only pairs with $q^2=z$ have nonzero weight. All are equality cases of (1). At these points $P=S$ and $r=0$, so the right side of (1) equals $2S$ for the positive sign and zero for the negative sign. Its average is $\overline S$. Consequently $\mathcal P=0$ and

$$
 E/144=-a/4-\overline S
   =-\frac{4\sqrt{4+\sqrt{10}}+4\sqrt{4+\sqrt{13}}+\sqrt8}{36}.
$$

Complex conjugation gives the opposite uniform flux at the same energy.

## 4. Proof of the scalar lemma

The right side of (1) is affine in $a$ and the left side is convex in $a$. Checking the two endpoints suffices. For either endpoint set $y=\sqrt{4+q}$, $t=s^2-4$, $z=t^2$. Use $\sigma=-1$ on $0\le y\le a$ and $\sigma=1$ on $a\le y\le4$. For a fixed branch and $\rho$, the difference of the right and left sides of (1), multiplied by $t>0$, is a polynomial in $s,y$ of bidegree at most $(18,16)$. Indeed $z$ has degree four in $s$, $q$ has degree two in $y$, $P$ has degree four in $z$, $C,B$ have degree three in $z$, and $\lambda$ has degrees at most two in $z$ and four in $q$.

### A test near a point of equality

Write $s_j=\sqrt{4+\sqrt j}$, $G=(s-s_{10})(s-s_{13})$, $W=s_{16}-s$ and

$$
 U_*=\frac{P-S}{G^2W},\qquad V_*=\frac{16tsC-1}{GW},\qquad
 H_*=\frac{16t^3s B-t+8sS}{GW}.
$$

These are polynomials in $s$. The first numerator vanishes at $s_{10},s_{13},s_{16}$ with the first two roots double by the derivative conditions. The other numerators vanish at the same three points by $16tsc=1$ and $16t^3sb=t-8sS$. All three divisors have leading coefficient $-1$. The checker uses polynomial division with real balls to enclose the quotients. Divisibility follows from the identities just given.

Set $x=q-\sigma t$. Consider first the unmodified cubic

$$
 P_z(q)=S+(c+bq)r+qS/t=(q+t)^2[c+b(q-2t)] .
$$

On the negative branch $g=0$. On the positive branch $P_z(t)=2S$, $P_z'(t)=1/(4s)$ and

$$
 g(q)-2S-\frac{x}{4s}
 =\frac{y-s}{2}-\frac{y^2-s^2}{4s}
 =-\frac{x^2}{4s(y+s)^2}.
$$

It follows on both branches that

$$
 P_z(q)+\lambda r^2-g(q)=x^2D_*,
 \qquad D_*=c+b(q+2\sigma t)+\lambda(q+\sigma t)^2
       +\frac{\mathbf 1_{\sigma=1}}{4s(y+s)^2}.
$$

Restoring the modified coefficients, the difference in (1) before multiplication by $t$ becomes

$$
\begin{aligned}
 &G^2W(1+\sigma\rho)U_*+xGWE_*+x^2D_*,\\
 E_*&=\frac{\rho G U_*}{t}+(q+\sigma t)
          \left(\frac{V_*}{16ts}+\frac{qH_*}{16t^3s}\right).
\end{aligned}
$$

Since $W\ge0$ and $|\rho|<1$, sufficient conditions for nonnegativity are

$$
 U_*>0,\qquad D_*>0,\qquad 4U_*(1+\sigma\rho)D_*-W E_*^2>0. \tag{5}
$$

Indeed when $W>0$ the form in $(G,x)$ is positive definite. When $W=0$ it reduces to $x^2D_*$. In either case equality requires $x=0$ and $GW=0$.

### Covering the rectangles

Run **python -I -B scalar.py** in this directory with Python 3.12 and python-flint 0.9.0. The [checker](scalar.py) uses 440-bit Arb real balls and integer arithmetic. Each endpoint gives ten closed rectangles from the two branches and five intervals of $z$. Their coordinate ranges in $(s,y)$ follow by monotonicity. Each rectangle maps affinely to the unit square. The checker determines the tensor Bernstein coefficients of the polynomial multiplied by $t$ using the full grid $(i/18,j/16)$. In one variable the degree-$n$ evaluation matrix has entries

$$
 M_{ij}=\binom n j i^j(n-i)^{n-j}/n^n,\qquad 0\le i,j\le n,
$$

with $0^0=1$. It is invertible since a degree at most $n$ polynomial is determined by $n+1$ distinct values. If $A$ contains the grid values, the coefficients are $M_{18}^{-1} A (M_{16}^{-1})^\mathsf{T}$. Every coefficient is bounded below by flooring the lower endpoint of the scaled ball after multiplication by $10^{35}$. Strictly positive lower integers certify strict positivity because the tensor basis is nonnegative and sums to one.

On subdivision the checker alternates directions, starting with $y$. The midpoint de Casteljau rule uses only positive half-averages, so lower bounds remain valid. The function `split` uses integer sums with powers of two cleared, multiplying both children by the same positive factor $2^n$ in the split direction. Starting at depth five, (5) is a second test on the full current rectangle, independent of the rounded coefficients. An unresolved cell at depth 38 raises an error.

The [verification log](scalar-results.txt) records 9,107 cells proved by Bernstein positivity and 1,133 by (5). Maximum depth is 23. All endpoint equality cases follow from (5) and the direct values at $q=\pm\sqrt z$ on the three nodes. Concavity of the difference in $a$ preserves strict positivity off these points at interior values of $a$. This proves (1).

