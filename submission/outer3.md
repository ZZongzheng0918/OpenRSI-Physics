# Two-time heat inequalities and a smaller frequency window

Zongzheng Zhang, Tsinghua University  
Research supplement for [PC-90962](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605)

For a bounded open convex planar section $\Omega$ of area $\pi$, let $Q_\Omega$ be the integral of the solution to $(-\Delta+i\omega)u=1$ with zero trace. Write $B$ for the unit disk, $k=\sqrt\omega$ and $r=P(\Omega)/(2\pi)=1+d$.

**Theorem.** For every nondisk, $|Q_\Omega|<|Q_B|$ under either condition
$$
                   \omega d\ge1.365,\qquad \omega\ge4500.          \tag{OT1}
$$
In particular the following thresholds $D$ on $\omega d$ suffice for the indicated closed bands.
$$
\begin{array}{c|cccc}
 k &[7.5,13]&[13,40]&[40,55]&[55,67.5]\\ \hline
 D &1.35&1.1&1.3&1.125
\end{array}                                                       \tag{OT2}
$$
The proof uses a two-time consequence of the convexity of the derivative of an erosion area before extinction. It bounds the error from extinction using a finite set of directions for the centered Brownian path. The result leaves some intermediate frequencies and small positive perimeter deficits open.

## 1. Two-time inequalities

Use the spectral probability measure in [the heat note](heat_extra.md). Its weights are the squared integrals of real orthonormal Dirichlet eigenfunctions divided by $\pi$. For $y=\lambda/k^2$ set
$$
 F=i k^2 Q_\Omega/\pi=\mathbb E\frac{1+iy}{1+y^2},
 \qquad Y(p)=\mathbb E e^{-p^2 y}.
$$
For any $p>0$ set $u_p=p^2y$, $L_p=e^{-u_p}$, $z_p=rp/k$. Given an upper bound $r\le R$, put
$$
 \rho_*=R-\sqrt{R^2-1},\qquad
 b_p=(0.95\rho_* k/p)^2,\qquad
 E_p=12\,\frac{Rp}{k}(1+b_p)e^{-b_p}.
$$
We claim, for $0<a<p$,
$$
 \begin{aligned}
 \mathbb E[-2u_p^2 L_p]&\le -1.12837915 z_p+E_p,\\
 \mathbb E\left[\frac{p}{a}u_a L_a-\frac{a}{p}u_p L_p
                  -2(1-a/p)u_p^2 L_p\right]&\le E_p .
 \end{aligned}                                                     \tag{OT3}
$$

Take a Brownian path of generator $\Delta$ run to time one, with convex hull $K$. With $D=\overline\Omega$ define
$$
 g(p)=|D\ominus(p/k)K|/\pi,\qquad M=V(D,K)/\pi ,
$$
where $V$ denotes mixed area. As in [Sections 2–3 of the heat note](heat_extra.md), $Y(p)=\mathbf E g(p)$ under path expectation, $\mathbf E M=2r/\sqrt\pi$ and $g'(0+)=-2M/k$. Each $g$ is decreasing and convex, equal to zero after extinction at a random parameter $\tau$. Its derivative **before extinction** is convex. Indeed there $g'(p)=-2V(D\ominus(p/k)K,K)/(\pi k)$, and the mixed area is concave by inclusion, monotonicity and Minkowski interpolation.

Fix $a\ge0$. In distributions on $p>a$ we therefore have
$$
 g'(p)-g'(a+)-(p-a)g''(p)\le (2M/k){\bf1}_{\{\tau\le p\}} .
$$
Before extinction the tangent inequality for $g'$ gives a nonpositive left side. After extinction $-g'(a+)\le2M/k$. Any atom of $g''$ at extinction has the favorable sign. The uniform pathwise derivative bound $2M/k$ is integrable, so averaging also gives the prescribed right derivative at $a=0$.

To control the right side, let $X_s$ be the path and put $Z=\max_{0\le s\le1}|X_s-X_1/2|$. We have $M\le rZ$ by translation invariance and monotonicity of mixed area. The section contains a disk of radius $\rho_*$ by integrating the inner perimeter bound $P(l)\le 2\pi(r-l)$ as in [the exit estimate](tail.md). Thus $\tau\le p$ implies $Z\ge\rho_* k/p$.

Take ten equally spaced directions and let $W_j$ be the maximum projection in direction $j$ of the centered path $X_s-X_1/2$. At least one satisfies $W_j\ge0.95 Z$ since $\cos(\pi/10)>0.95$. By the reflection calculation in [Section 3 of the heat note](heat_extra.md), each $W_j$ has density $4w^2 e^{-w^2}/\sqrt\pi$ for $w>0$. Consequently
$$
 \frac pk\mathbf E[M{\bf1}_{\{\tau\le p\}}]
 \le \frac{Rp}{0.95k}\sum_{j=1}^{10}
      \mathbf E[W_j{\bf1}_{\{W_j\ge\sqrt{b_p}\}}]
 =\frac{20Rp}{0.95\sqrt\pi\,k}(1+b_p)e^{-b_p}
 \le E_p .
$$
Multiplying the averaged distributional inequality by $p/2$ now gives a pointwise upper bound $E_p$ for
$$
          \frac p2\{Y'(p)-Y'(a+)-(p-a)Y''(p)\},
$$
since both sides are continuous for $p>a$. For $a>0$ differentiate the spectral representation to get the second line of (OT3). For $a=0$ use $Y'(0+)=-4r/(k\sqrt\pi)$ from the path formula, giving the first line. This avoids differentiating individual spectral terms at zero.

## 2. What is certified

We use three lists of scalar rows in this order.

| List | Range of $k$ | Bound used for $R$ on a band with left endpoint $l$ |
|---|---|---|
| [First](outer3.json) | $[7.5,78]$ | $1+0.225/l$ |
| [Second](outer3_high.json) | $[55,78]$ | $1+1.5/l^2$ |
| [Third](outer3_join.json) | $[78,90]$ | $1+2/l^2$ |

The first restriction follows from (IB1) of [the inverse-frequency estimate](innerband.md). The second is available because the first list already proves comparison for $\omega d\ge1.5$ throughout $[55,78]$. The third follows independently from the $K=64$ row of [the two-point estimate](outer2.md). In all cases we can omit sections already proved strictly inferior.

Each band is a list $[a,b,D,\text{rows}]$, with the two endpoints of $k$ and the sufficient threshold $D$ on $\omega d$ stored in thousandths. The rows on each band cover the whole closed interval $[-2.829,2.829]$ for $v$ in
$$
             \operatorname{Im} F=\sqrt2 t+v t^2,\qquad t=r/k .
$$
This interval suffices by (OP2) in [the two-point estimate](outer2.md). Each row has two endpoints of $v$ in thousandths, a slope $\alpha$, a constant $c$, and a list of terms $[j,p,a',w]$. The slope, constant and weights $w$ are stored in units of $10^{-11}$. The two kernel parameters $p,a'$ are stored in hundredths, with $a'=0$ unless $j=5$.

As in [the earlier scalar comparison](innerband.md), the inequality to check is
$$
       \frac{1+\alpha y}{1+y^2}\le c+\sum w f_j(y)                 \tag{OT4}
$$
starting at $y=5.78/(b/1000)^2$ rounded down to a multiple of $2^{-34}$. This lower limit is justified by Faber–Krahn as in [the reciprocal-derivative note](inverse.md). For types $0$ through $3$ the functions $f_j$ are
$$
 L_p,\quad (u_p/2-u_p^2)L_p,\quad (1+u_p)L_p,\quad
                    (1+u_p-2u_p^2)L_p .
$$
Types $4,5$ use the first and second test functions in (OT3), respectively, with $a=a'$ in the second test.

## 3. Checking the continuous spectral variable

The [verifier](verify_outer3.py) combines terms with the same value of $p$ into a polynomial of degree at most two in $u_p$ times $e^{-u_p}$. The mixed term in (OT3) contributes at both parameters. Each coefficient is rounded down in units $10^{-15}$, which is safe for every $u_p\ge0$. Write $D(y)$ here for the resulting right side of (OT4) minus its left side.

On each octave $[b_0,2b_0]$ use a bound $M$ on $|D^{(4)}|$. The rational function contributes at most $27/\max(1,b_0^5)$ using the real part of $(1-i\alpha)/(1-iy)$ with $0\le\alpha\le1/2$. For a polynomial $P$ multiplying $e^{-u_p}$, the fourth derivative is
$$
                 p^8 (P-4P'+6P'')e^{-u_p}.
$$
Take absolute coefficient values, the upper endpoint for powers and the lower for the exponential. When the lower $u_p$ is at least 64 use $u_p^j e^{-u_p}\le10^{-15}$ for $0\le j\le6$, valid by monotonicity and the exponential series at 64. For the fourth derivative this uses $p^8=u_p^4/y^4$. The same exponential bound with $j\le2$ covers both function and derivative evaluations there. For $y\ge2^{20}$ all $u_p\ge64$ and the rational function is at most $2^{-20}$. The verifier checks the remaining tail against $c$.

For a subinterval $[x,x+h]$ take the four cubic Hermite coefficients in Bernstein form
$$
       D(x),\quad D(x)+hD'(x)/3,\quad
       D(x+h)-hD'(x+h)/3,\quad D(x+h).
$$
The criterion is that each is at least $Mh^4/384$. Indeed the Hermite error is bounded by $M(y-x)^2(y-x-h)^2/24$ from interpolation with repeated nodes. The verifier evaluates the coefficient lower bounds using directed integer arithmetic, subdividing on the mesh $2^{-34}$ if needed. The final octave is truncated to end at $2^{20}$.

## 4. The expectations and the continuous parameter comparison

Let $q=1/k$, $t=r/k$, $c_*=1.12837915<2/\sqrt\pi$. Use (E1) of [the heat note](heat_extra.md), with its proof retaining this lower bound on $2/\sqrt\pi$. In the order of the four original kernels the upper bounds are
$$
 \begin{aligned}
 &1-2c_*pt+1.387 p^2 t^2,\\
 &-(pq)^2/2+(T(2pRq)+U(pRq))/2,\\
 &1-c_*pt+T(pRq),\\
 &1-2c_*pt+T(2pRq),
 \end{aligned}
$$
where $T(z)=1.129z(1+z^2)e^{-1/z^2}/(2+z^2)$ and $U(z)=0.847z^3 e^{-1/z^2}$. The proof of (E1) uses the exact initial slope and $\mathbf E M=2r/\sqrt\pi$, so the same rounding improvement applies to all three linear terms. The other two bounds are (OT3). All positive tails increase with $q$. On a closed frequency cell freeze them at its smallest $k$, keeping $R$ from the original band. For $E_p$ the verifier rounds $\rho_*$ downward before evaluating $(1+b_p)e^{-b_p}$ since the latter decreases in $b_p$.

After taking expectations in (OT4) the result has the form
$$
 \operatorname{Re}F+\alpha\operatorname{Im}F\le
     L=C+B_1t+E q^2+G t^2+\text{tails},
         \qquad B_1,E\le0,\quad G\ge0 .
$$
For $J=\sqrt2t+vt^2$, positivity of $\operatorname{Re}F$ gives $|F|^2\le (L-\alpha J)^2+J^2$. The bound is convex in $v$, so each row needs only the two endpoints of its interval in $v$. It decreases in $t$ throughout the required range. Indeed put $q_*=1/l$, $t_*=Rq_*$, $V=2.829$ and $J_*=\sqrt2t_*+Vt_*^2$. The verifier checks
$$
 \begin{aligned}
 &\sqrt2>2Vt_*,\qquad g=C+B_1t_*+Eq_*^2-\alpha J_*>0,\\
 &-B_1-2Gt_*>0,\qquad
 g(-B_1-2Gt_*)>J_*(\sqrt2+2Vt_*).
 \end{aligned}
$$
This gives $L-\alpha J\ge g$ with derivative at most $B_1+2Gt_*$, and bounds $J,J'$ by $J_*,\sqrt2+2Vt_*$.

For a threshold $D$ on $k^2d$ substitute $t=q+Dq^3$ in this upper bound. As a disk lower bound use $1-\sqrt2q+q^2-0.45 q^3$ by (IB2) for $k\ge7.5$. For bands starting at or above 25 use $1-\sqrt2q+q^2-0.177q^3-0.804q^4$ by (OP4). The difference of the square of the disk lower bound and the upper bound on $|F|^2$ is a polynomial of degree at most twelve in $q$. The two rational bounds for $\sqrt2$ are used before squaring, rounding up in the disk subtraction and $J$, down in $-\alpha J$. All expressions to be squared are positive at these replacements.

Map each reciprocal interval affinely to $[0,1]$ and lower bound the transformed polynomial by its constant term plus the sum of its negative nonconstant coefficients. The verifier requires strict positivity. If necessary it divides the original frequency interval into two closed children, recomputing the frozen tails.

## 5. Combining the bands and reproducing the check

The first two lists prove (OT2). On $[67.5,90]$ the second and third lists give a threshold no larger than $l^2/4000$ for each band with left endpoint $l$. Thus for any $k$ in that range, $d>1/4000$ suffices. For $\sqrt{4500}\le k\le67.5$, $d>1/4000$ implies $k^2d>1.125$, also sufficient. In both ranges the remaining $d\le1/4000$ is covered by [the angular band estimate](bands.md) since $\sqrt{4500}>64$. Above 90 the same note applies without a perimeter restriction since $90^2>8000$. This proves the frequency claim of (OT1).

Finally, if $k^2d\ge1.365$ and $k\le7.5$, then $kd\ge0.182$ as required in [the contact comparison](contact.md). For larger $k$ use (OT2) and the frequency claim just proved. This establishes (OT1) including both endpoints.

For the [verification program](verify_outer3.py) use Python 3.10 or later with assertions enabled and the local exponential bounds in [verify_stronger.py](verify_stronger.py). From the directory containing all three lists run

    python -I -B verify_outer3.py

The [recorded run](verify_outer3-output.txt) includes each band and the counts of accepted cells. The optional search (ancillary file `search_outer3.py` omitted) uses SciPy with no arguments for the first list, with the option `--refine` for the second, and `--join` for the third. No numerical accuracy of the search is assumed.
