# Explicit global bounds for oscillatory flow in convex pipes

Zongzheng Zhang, Tsinghua University  
Supplement to [PC-90962](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605) research note, sections 9 to 12 and two appendices

**Question.** In a bounded open convex planar section of area $\pi$ let $u$ solve $(-\Delta+i\omega)u=1$ with zero Dirichlet data. Put $Q_\Omega=\int_\Omega u$, $k=\sqrt\omega$ and $r=P(\Omega)/(2\pi)$. We compare the absolute value of the integrated response with the unit disk value. Earlier sections refer to the accompanying [stability note](proof.md). Only its distance identity in section 7 is needed for the large-frequency tail. The disk expansion is recalled here.

**Results.** Every nondisk has strictly smaller amplitude in the union
$$
 \omega\le29/4,\qquad r\ge28/25,\qquad k(r-1)\ge49/20.
$$
The original regions in [1] had thresholds $11/4$, $17/10$ and $18$. The global perimeter result uses convexity of heat content as a function of the square root of time, a second moment bound on the mixed area of a Brownian hull, and a finite set of spectral inequalities. Appendix A treats low frequencies by conformal mapping. Appendix B gives a separate torsion-based argument through $11/2$. Each proof specifies what arithmetic its certificate checks.

**Limit of this partial result.** Combine these estimates with Theorems 1 and 2 of the stability note. If a nondisk matches or beats the disk then, for the existential constants of those theorems, it must satisfy
$$
 d_0<r-1<3/25,\qquad
 \frac{29}{4}<\omega<\min\left(K^2,\frac{2401}{400(r-1)^2}\right).
$$
Strict comparison in that remaining regime is open here. This is an AI-assisted research manuscript for review.

1. X. Zhang and Z. Cui, [Physics Commons PC-90962](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605), [fixed original manuscript](https://github.com/DelicateNorman/oscillatory-pipe-flow/blob/27eb01a073e0cf630e768f8ab5d37ce10a250b32/proof.tex). Their notation and earlier comparison regions are used throughout.
