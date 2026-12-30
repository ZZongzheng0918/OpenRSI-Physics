# PC-91370 · Uniform quarter flux minimizes the energy on all 126 tori

[Problem](problem.json) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/13439) · Full solution manuscript, 30 December 2026

**The answer is yes.** For $L=4m$ with $2\le m\le127$, the minimizers have all plaquette products $i$ or all $-i$, and straight cycle products $(-1)^{m-1}$ in both directions. These conditions classify the fields up to gauge and complex conjugation. This is a computer-assisted mathematical proof prepared for review.

## Proof guide

* [The two smallest tori](sos18/proof.md) uses trace inequalities for [side eight](eight18/scalar.md) and [side twelve](twelve18/lemma.md), followed by integer Gram certificates on the actual finite bond torus. All twists and nonuniform fields are included. Positive definiteness also gives the equality classification.

* [Global proof](proof.md) covers the 124 sides $16,20,\ldots,508$ and identifies minimizing gauge classes. The preceding paper's threshold is 512. This draft uses Qiwei Zhang's scalar majorant and eight-step plane certificate, explicitly linked at a fixed revision in §1. These are external mathematical inputs. I checked the statements and their hypotheses, including optimization over both twists, against [the paper](https://arxiv.org/pdf/2612.30156) and the accompanying proof files. I subsequently reran the external [horizontal-gauge Gram audit](https://github.com/wildfew/square-lattice-flux/blob/49819e9a358c808b685ae2ab2a181737b80f5c7f/tools/audit_quarter_eight.py) on its pinned eight-step data and the scalar Bernstein tests on both slope endpoints. All 2,629 Laurent classes matched and all 14 positivity tests passed. The analytic plane estimates remain external inputs.
* [Independent check of the winding proof](audit18/review.md) explains precisely which plane estimates are used. The [small-side local analysis](local.md) adds strict Hessian bounds. The global proof at these two sizes is independent of the local estimates.
* The [integer walk audit](walks.py) derives the local walk coefficients, including the marked $K^3$ and domino terms in the proof. The checker uses integer-capable complex values only for evaluating the four roots of unity, where every sum and product stays exact. The bulk energy comparison uses the actual fixed-filling energy and includes the factor $L^2$ when passing from trace density to total energy.

## Replay

Use CPython 3.12 with assertions enabled and python-flint 0.9.0. Run these commands from the root. The final optional test also uses NumPy.

~~~sh
python -I -B walks.py
python -I -B check.py
python -I -B eight18/scalar.py
python -I -B twelve18/scalar.py
python -I -B sos18/verify.py
python -I -B audit18/independent.py
python -I -B local.py
python -I -B twelve18/cross.py
~~~

[The Gram log](sos18/results.txt) records 6 and 26 positive blocks, 775 and 2,769 nonconstant Laurent labels and the 12 exact directions controlling irrational coefficients. The [direct matrix tests](twelve18/cross.md) rebuild example fields independently, including two nonuniform fields at each size. Their role is regression testing. The identity in all phases is established by the integer expansion.

Recorded outputs are [walks](walk_results.txt), [winding](results.txt) and [Hessians](local_results.txt). The interval comparisons use strict lower or upper bounds. The minimum among printed Hessian intervals is selected using floats for reporting only. The tests check every momentum independently. The exploratory programs **pilot.py** and **local_test.py** do not enter the proof. They retain earlier estimates and a floating-point Hessian calculation respectively.

## Why the two smallest sides need a separate argument

The eight-step trace polynomial can involve paths of length 16. At $L=16$ straight length-four terms vanish in both residuals, so a winding of that length is impossible. For $L=12,8$ the same support argument no longer rules out winding. Moreover the current nonnegative costs in §4 fail even before charging any winding of the trace polynomial.

For example at $L=12$ consider only the four straight words of length three. In units $10^{-6}$ the coefficient checks in **check.py** give $|b_2|\ge10$, $|b_3|\ge1$, $Q_3\le8$. Even ignoring the term involving the finite-size mean, each straight word would cost at least
$$
 24+180+\frac{8}{15\cdot8}\left(40^2/3+8\cdot10^2\right)>292.
$$
Four such charges exceed the available 1100. At $L=8$ the marked coefficient alone has $|b_1|\ge100$ in the same units, so the current absolute remainder charge $18|b_1|$ already exceeds 1100. This limits the method only. It supplies no competing field.

## Research record

The initial path bound summed the odd-winding loss by Young's inequality and paid even winding by interchanging consecutive steps. It reached $L\ge20$. The next version separated the real and imaginary parts of the four-face factor, paired neighboring cosines, exploited signed cancellation between the incident terms in $R$ and $K^3$, and chose the cheaper of the two sorting orders. The quantized mean-flux estimate at $L=16$ then recovered the fourth coarse period. For the last two sizes a numerical derivative test suggested strict curvature. The proof replaces eigenvector calculations by interval Lagrange projections and uses gauge invariance to test Fourier traces. These are local computations and analytic arguments, without a new public submission.
