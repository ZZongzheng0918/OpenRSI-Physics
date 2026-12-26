# PC-90962 research log

26 December 2026, UTC. Research stage, prior to publication.

- 15:57–15:58. Checked the official entry PC-090962, expert review, accepted issue 8605. No solution found at selection by the short or padded number, title search or contribution table. Read the proposers' fixed paper and verification notes at 27eb01a073e0cf630e768f8ab5d37ce10a250b32. Their high-frequency region leaves sequences with k tending to infinity and k times the relative perimeter excess below 18.
- 15:59. Focus on a uniform neighborhood of the disk. Work with the complex bilinear energy of the complementary boundary response. A pullback by a smoothed radial displacement should give a third-order error bounded by a small Lipschitz factor times a quadratic norm with frequency-dependent weights. The formal Hessian suggested testing all angular modes via the modified Bessel logarithmic derivatives.
- 16:00. In log radius, compare the regular radial mode with the decaying solution for a constant potential at the boundary. The Wronskian removes the large common part of the logarithmic derivatives. Need control of the phase of the disk factor and of the tail on the half-line.
- 16:01–16:03. In log radius the regular squared amplitudes are positive mixtures of exponentials. For modes at least two this compares two opposite exponential weights. Applied the energy estimate to the error from the frozen boundary potential. At k at least 48 the final relative remainder is bounded by 0.66 against a real component at least 1/sqrt(2). In the compact range a first test with the requirement 3|Im A| < Re A did not certify interval 22. The needed pair of weaker bounds using 2 in place of 3 succeeded on 9216 closed intervals and 98 angular modes.
- 16:04–16:08. Pulled the energy back with a tangentially smoothed radial motion and used the complementary boundary field at high frequency. Estimated the quadratic remainder uniformly in the weighted mode sum. Positivity of the curvature measure of the polar body implies a one-sided distributional bound on the radial second derivative. Applying a shifted Fejer kernel to the resulting measure controls the angular tail. Small cosine corrugations give matching two-scale examples. Combined with a real boundary comparison for high perimeter and the proposers' distance identity for bounded perimeter.
- 16:09–16:12. Three independent AI audit passes examined the shape coefficient and integer arithmetic, the uniform nonlinear remainder and the geometric tail estimate, and high-frequency control for arbitrary convex sections. Clarified fixed-frequency continuity, the first harmonic, sign margins and boundary pairings. Separately computed direct complex flows by a conformal change of variables. The 20 cases of two-amplitude extrapolation agreed to 1e-4 relative tolerance. Recorded the compactness consequence for any genuine counterexample. Local partial result only.

- 16:23–16:33. Rechecked the accepted problem and proposer manuscript. Explored positive-shift resolvents, heat moments, an auxiliary real saddle problem, Brownian erosion and conformal pullback. A spectral search using just positive shifts lost too much information in the middle range. Some trial LPs did not converge. Their numerical values are not inputs to any proof.
- 16:34–16:43. Bounding a second moment of the Brownian support via Gaussian differentiation and proving convexity of heat content in square root time gave two useful inequalities on the whole spectral distribution. A first rational certificate worked at perimeter ratio 1.18. The retained sharper certificate covers 85 rectangles, using an interval check with the angular projection loss and spectral curvature explicitly subtracted.
- 16:44–16:50. Cross-checked the low-frequency results from two independent approaches. The heat moment argument reaches 11/2. A conformal argument taking account of the missing second coefficient reaches 29/4. Checked the four-index Green kernel and radial denominators, torsion constraint, rotation and series errors.
- 16:50–16:54. Kept the positive area of the Brownian hull until extinction. A variance bound on the lost paths gives the second certificate, reducing the perimeter threshold to 1.12. On the first run the checker finished its comparisons but raised a name error when printing counts. Corrected the reference to the shared grid and reran successfully. Tightened the analytic high-frequency split to 1.064 giving the joint threshold 2.45. The open region in the supplement still prevents a full solution.

- 16:56–17:06. The six checks of the two manuscripts passed from an extracted archive. A further investigation found loss in the real Dirichlet estimate when the imaginary component of a conformal perturbation is discarded. Restored a real test function in the saddle identity. For a single angular mode the resulting lower bound is cubic in the squared amplitude parameter. Replaced expensive direct interval subdivision with bounded second derivatives, fixed endpoint directions and Bernstein coefficients. All 1336 subintervals from 29/4 to 49 passed. The separate phase note covers this result. Multiple modes are still open.

Commands in this directory

    python -I -B verify_modes.py

    python -I -B verify_stronger.py
    python -I -B verify_curvature.py
    python -I -B verify_low.py
    python -I -B verify_conformal.py
    python -I -B typeset_supplement.py

    python -I -B verify_hessian.py
    python -I -B check_shapes.py
    python -I -B typeset.py

## Interacting modes, 26 December 2026, UTC

- Derived a trial from the full complex disk resolvent, with a diagonal quadratic term fixed by the Hessian. Counted the resonant triples with output index m+n-1. Bounded the remaining source in the energy norm and completed the square in the output coefficients. The check covers 7244 closed frequency intervals through 256 with the shape hypotheses in mixture.md.
- Used convex subordination and support restrictions to treat classes of infinitely many coefficients without an assumed small amplitude. Corrected the ordered-pair count in the periodic case to ((l-1)/m-1) positive part, with different nonperiodic count (l-2m) positive part. Verified all six classes in gaps.md including the infinite tail. No finite-band hypothesis on the boundary is used.
- For arbitrary convex sections, combined the planar eigenvalue and torsion inequality with spectral tests, angular projection, and a triangular assignment of the cubic costs to output coefficients. This proves the claim through 10. Added the separate weak lower semicontinuity and strong-weak pairing argument for the limit of the polynomial estimates.
- Used the convex hull of a Brownian path translated by half the negative endpoint to sharpen the estimates for extinct erosions. The certificate covers 80 spectral rectangles for the all-frequency result at relative perimeter at least 1.06. Separately, the distribution of distance to the wall under minus its Laplacian is a mixture of uniform laws ending at the inradius. Projecting the exit-time representation before integration lowers the joint threshold to 5/4. A second pass on 3000 distance cells checked the signs used for the exponential bounds as well.
- In the interval from 10 to 14 the split is at relative perimeter 1.038. For smaller perimeters the variance of the square-root derivative implies a coefficient bound. The test with the real part of one minus the normalized reciprocal derivative cancels the conformal Jacobian denominator in the saddle functional. This permits a coupled estimate even with radial weights of changing sign. Checked 30 spectral rows, 2517 finite spectral intervals and the half-line tail. Verified four bands, 128 frequency blocks, 32 coefficient intervals and the mode tail. On review the kernel in the written proof required exponent L-1 in place of L. Bounding the products on the omitted interval by 0.72/(ij) proves the allowance already used in the code for L at least six. The final proof includes the corrected exponent and argument.
- Derived conditions on an extremal at the first possible contact. A corner cannot maximize the amplitude. Straight segments require separate averaged and one-sided conditions. The pointwise identity away from segments cannot simply be imposed on them.
- A first floating-point attempt to extend the perimeter comparison to 1.038 lost the required margin at x near 4.5. It did not exhibit any physical counterexample. The scalar part of each heat certificate row holds at every frequency. Reused all 80 rows with new angular intervals and integer bounds on their union. The five ranges took 205, 169, 418, 159 and 32 accepted frequency subintervals. This gives the all-frequency condition r at least 1.055 and the joint condition k times d at least 0.285 through frequency 576. The angular verifier uses the same heat certificate as the prior heat check and is rerun on extraction.
- Reproduced the six added verification scripts from temporary extracted trees and compared their stdout with the archived records. The prior seven programs, including one floating-point consistency check, and their inputs were compared byte-for-byte with the verified earlier archive. Computer assistance covers the stated scalar claims. The analytic parts of the argument have been reviewed locally and are not formal proof objects.
- This is a partial result. The general comparison for intermediate frequencies above 14 remains unresolved. No public post at that stage.

Commands in this directory

    python -I -B verify_mixture.py
    python -I -B verify_gaps.py
    python -I -B verify_heat_extra.py
    python -I -B verify_angles.py
    python -I -B verify_coupling.py
    python -I -B verify_inverse.py
    python -I -B verify_tail.py
    python -I -B typeset_multimode.py


## Submission check

- 26 December 2026, after 18:01 UTC. Rechecked the official instructions and problem. Found submission 9437 by Xinglang Zhang and Zhiqing Cui, posted during our research. Read their pinned stability proof and compared its scope with the fixed local archive. The local and high-frequency existence statements overlap. This partial submission asks for assessment of the explicit regions and the mode classes. No priority claim for the overlaps.
- Preserved the research snapshot and selected timestamped tool excerpts. The trace manifest describes the omissions. Early experiments and intermediate filenames in the trace can differ from the final scripts. See the root README for statements, sources and replay. Subsequent exploratory work is excluded.
