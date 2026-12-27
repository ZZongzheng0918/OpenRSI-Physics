# A sharper perimeter threshold from the heat curvature

## 12. Strengthening the perimeter threshold to 1.12

**Theorem 4.** For every bounded open convex section of area $\pi$ with $r\ge28/25$, and every positive frequency, the disk has strictly larger amplitude.

It remains after Theorem 3 to consider $1.12\le r\le1.17$. In this range we can strengthen the second inequality of (20). The key is to retain the area of each Brownian hull up to the last scale at which it fits in the section.

Use the notation of §9 and set $a_K=|K|/\pi$. First $\mathbf E a_K=1$. Indeed the planar support function formula for area is
$$
 |K|=\tfrac12\int_0^{2\pi}(h^2-h'^2)\,d\theta,\qquad
 h(\theta)=h_K((\cos\theta,\sin\theta)).
$$
It follows for smooth support functions by the usual normal parametrization and integration by parts. Circular smoothing and addition of small constants pass to the general case by area continuity and $H^1$ convergence. In any fixed direction, the support is attained at the unique time $T$ of the maximum of a one-dimensional Brownian motion almost surely. For uniqueness, two distinct maximizing times would give equal maxima on separated intervals with rational endpoints, an event of probability zero by the independent Gaussian increment in the gap. At a unique maximizer $h'$ equals the perpendicular coordinate there, by differentiating the maximum (or squeezing the difference quotient between nearby supporting points). The perpendicular motion is independent. Time reversal with a sign change gives $\mathbf E T=1/2$, so $\mathbf E h'^2=2\mathbf E T=1$, whereas $\mathbf E h^2=2$. This proves the claim by integration.

For each path let $\tau$ be the extinction scale of the erosion, so $A(s)>0$ exactly for $0\le s<\tau$. Almost surely $0<\tau<\infty$. On this interval
$$
                  A''\ge 2|K|
$$
as measures. For polygons, $D_s\supset D_{s+h}+hK$ and the mixed area derivative in §9 imply $A'(s+h)-A'(s)\ge h\int h_K\,dS_K=2h|K|$. Passage to the limit works on every compact interval before extinction. The second derivative of the zero extension is nonnegative everywhere by convexity. The area tends to zero at extinction, since a nonempty interior at that scale would leave clearance for a further increase. Integrating the strengthened inequality from zero to extinction gives
$$
       a_K\le 2 M u-u^2,\qquad u=1/\tau .
$$
The initial slope is $-2\pi M$, either by the mixed area derivative or by passing to the limit in the integrated polygon inequality.

Put $m=\mathbf E M=2r/\sqrt\pi$. If $d_s=1-2ms>0$ and $\tau\le s$, then
$$
 (M-m)^2-d_s(2Mu-u^2)=(M-m-d_s u)^2+2m d_s u(su-1)\ge0.
$$
It follows from (19) that
$$
 \mathbf E[a_K\,\mathbf 1_{\{\tau\le s\}}]\le
 \frac{(2\log2-4/\pi)r^2}{1-4rs/\sqrt\pi}.
$$
Integrating the inequality for $A''$ against nonnegative smooth compactly supported tests and averaging proves
$$
 \frac{d^2}{ds^2}H(s^2)\ge 2\mathbf E[a_K\,\mathbf 1_{\{\tau>s\}}].
$$
The distributional inequality suffices, since the lower bound after applying the preceding estimate and taking the maximum with zero is continuous, and the heat content is smooth for positive time.

For $z=p/x$ define $\eta(z)=0$ if $2.257z\ge1$, and otherwise
$$
 \eta(z)=\max\left\{0,0.730-\frac{0.115}{1-2.257z}\right\}.
$$
At $s=p/k$ we have $rs=z$. Since $1/1.17^2>0.730$, $2\log2-4/\pi<0.115$ and $4/\sqrt\pi<2.257$, we have proved
$$
        \mathbb E J(p^2 y)\le-\tfrac12 z^2\eta(z). \tag{23}
$$
Thus the upper bound $U(x)$ in §10 can be reduced by $\frac12\sum_p B_p(p/x)^2\eta(p/x)$.

**Verification and coverage.** For $2.25\le x\le17$, the new [certificate](curvature.json) proves $|F_\Omega|<B(1.12x)$ by (22) and (23). In each subinterval $[a,b]$ use the lower bound
$$
 \tfrac12\sum_p B_p(p/b)^2\eta(p/a)
$$
for the reduction, by monotonicity of $\eta$. All other steps are those of §10. The independent [integer verifier](verify_curvature.py) reuses the spectral test of [verify_stronger.py](verify_stronger.py). It checks 61 rectangles and 447 accepted subintervals as recorded in [the run log](verify_curvature-output.txt). The optional search (ancillary file `search_curvature.py` omitted) has no role in verification.

For $x<2.25$, $k^2<(2.25\cdot1.17)^2<29/4$, covered by Appendix A. For $17\le x\le36$, $k\ge1.12x\ge x+2$ and (21) applies. For $x\ge36$ use the last paragraph of §11. This proves Theorem 4.
