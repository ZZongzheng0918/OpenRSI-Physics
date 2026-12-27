# Two-sided finite-width tests and a quantitative crossing

Use (16) of the [submitted proof](https://github.com/ZZongzheng0918/pc-90963-floating-strip/blob/974903321ea4d577928e0f7ba40a4701c50ebf27/submission/proof.md), with $c=\gamma t$ and $d=1-t(1-\eta)+\gamma(1-t)$. At threshold $c=\gamma$, $d=\eta$.

## 1. Both ends of the finite interval

Let $P_A$ be the minimum for $w(0)=0,\ w(a)=1$ of
$$
\int_0^a\{(w'')^2+A(w')^2+d w^2\}\,dx-2\nu w'(a),\qquad A\ge2.
$$
Dropping the water cost gives $P_2\le m(a,t,\eta)$. At $t=1$ use $u=w e^{-z}$ on the plate, continued by $e^{-z}$ with arbitrarily slow cutoff. Its water cost tends to $\|w'\|^2/2$, so $m(a,1,\eta)\le P_{2+\gamma/2}$.

For $0<d<1$ choose $\alpha>\beta>0$ with $\alpha^2+\beta^2=A$, $\alpha\beta=\sqrt d$. The unique minimizer is
$$
w(x)=\frac{(\nu-\beta^2)\sinh(\alpha x)}{(\alpha^2-\beta^2)\sinh(\alpha a)}
 +\frac{(\alpha^2-\nu)\sinh(\beta x)}{(\alpha^2-\beta^2)\sinh(\beta a)} .
$$
It solves $w''''-Aw''+dw=0$, $w''(0)=0$, $w''(a)=\nu$. The energy difference for any other admissible function equals the positive homogeneous form on the difference. Integration by parts gives $P_A=(A-\nu)w'(a)-w'''(a)$. Thus
$$
P_A=\frac{\beta(\alpha^2-\nu)^2\coth(\beta a)
             -\alpha(\nu-\beta^2)^2\coth(\alpha a)}
            {\alpha^2-\beta^2}.
\tag{A1}
$$
The first coefficient is positive since $\alpha^2>1$. Replacing $\coth(\beta a)$ by the strictly smaller $\coth(\alpha a)$ gives
$$
P_A>\frac{\coth(\alpha a)}{\alpha+\beta}
   \left[d+(A-2\nu)\sqrt d-\nu^2\right].
\tag{A2}
$$
The polynomial identity for this simplification is checked by exact interpolation. In particular $m\le0$ forces
$$
 d+2(1-\nu)\sqrt d<\nu^2,\qquad d<H_2\le(\tfrac{\sqrt2-1}{2})^2<0.043 .
$$
This proves the obstruction stated in [Qian's #9207](https://github.com/OpenRSI-Foundation/physics-commons/issues/9207) directly at finite width without dropping a central boundary term. If $d$ is initially unrestricted, (3) with the extra exterior term nonnegative gives $\sqrt d<0.251$ at any nonpositive minimum, making (A1) applicable. As $a\to\infty$, (A1) tends to the bracket in (A2) divided by $\alpha+\beta$, agreeing with (24).

## 2. A strict lower bound on the crossing speed

At a zero the rank-two quotient in Section 2 must exceed one because $d>0$ and $w(a)=1$. This gives $a>6$ and
$$
 a\nu^2>2\sqrt2(1-\nu/2)^2\tanh(\sqrt2 a)>1.59,\qquad a>6.36 .
$$
This recovers the width bound reported in #9207. The estimate after (4) gives $c<0.58a$, so $T=\sqrt c(1+c/2)^{1/4}<0.40a$ by substitution at $a=6.36$ and monotonicity of the resulting bound on $T/a$.

By $d<0.043$ the root of $D$ has $\ell>1-0.148^2$, $r=\sqrt\ell>0.988$ and $\kappa<0.148$. The residue $C$ in (11) exceeds $0.575$. Indeed $c|V(\ell)|<0.38T<0.34(1+c/2)$ by (8) and $\max_{y\ge0} y/(1+y)^{3/2}=2/(3\sqrt3)$. Subtract $0.575$ times the denominator of (11) from the numerator. Before the trace error the constant part is at least $0.5-0.15\ell\ge0.35$ and the coefficient of $c$ is at least $0.5-0.575/(2r^3)>0.17$. Hence $\ell C>0.562$.

On $k=x+0.9i$, $|k|^2/|s-\ell|\le0.81/(0.81-0.148^2)<1.03$. The two integrals in (12), divided by $a$, are thus bounded by
$$
\begin{aligned}
&1.03\pi(0.56/a+1.3T/a)<2,\\
&1.03\{\pi(0.60/a+0.81c/a)+6(0.51)T/a\}<3.10 .
\end{aligned}
$$
Here (7) uses $\nu+d/0.81<0.56$ and $\nu+d(1+1/0.81)<0.60$. The logarithmic derivative of $a\sinh(0.148a)/\sinh(0.9a)$ is at most $2/a+0.148-0.9<0$. Dividing each error in (12) by $R=\kappa/\sinh(\kappa a)$ gives bounds $0.195$ and $0.302$, respectively. By (12) and (15),
$$
 w'(0)>0.38R,\quad h'(0)>0.26R,\qquad
 -m_a>0.197 R^2. \tag{A3}
$$
These estimates are at zeros only. The transport in (15) translates the exterior exactly even when $t<1$. We never differentiate the edge trace at the corner. Equations (17)–(18) give $-\lambda'(a)>0.394\,pR^2/M(w)$ with the normalized full odd eigenfunction.

Run `python -I -B crossing_check.py`. The script uses fractions, the Machin identity with alternating bounds for $\pi$, and odd Taylor sums with geometric tails for $\sinh$. The estimates above reduce the constant checks to endpoint bounds.
