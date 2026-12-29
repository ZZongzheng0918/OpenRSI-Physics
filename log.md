# Research record

29 December 2026 UTC. Zongzheng Zhang, Tsinghua University. Local working draft prepared with ChatGPT Codex assistance for derivation, independent critiques, code and verification. This is a concise research record.

## Question and attribution

The [official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/12090) and [supporting proof by Xinglang Zhang and Zhiqing Cui](https://github.com/DelicateNorman/two-gap-erasure/blob/80aab1cfa836b08a02a11ab8c29e885b3fd8df29/proof.md) supply the formulation, the fluctuation identity and sorting tools, the earlier lower bound 0.6485 and a finite upper bound. The problem permits a characterization independent of bath size. I address this option. The cited lower bound is background and is not required by the new proof.

## Steps and corrections

- Reformulated small excess heat as a second moment in the limit. The mean displacement conditioned on standardized input energy is fixed. Slow resonances prevent either spin population from disappearing, including degenerating choices of gaps.
- Retained the phase in a two-dimensional integer basis. A rational direction requires a conditional first moment on each circle. Matching the local atom positions without that constraint gives an unjustified relaxation.
- Used a fixed translation of the counts and both strict and inclusive cumulative ranks. This gives a uniform bound, an explicit offset, and the same conditional mean as the fluctuation calculation. Integrated over real energy centers with a partition of unity to handle merged atoms.
- In an irrational direction the phase comparison initially looked like a separate optimization. Constructing stationary plans makes flux differences constant. Two independent normal rank offsets give the self-comparison. A triangular basis approximation and the modular phase construction connect this bound to the first family.
- Checked ties, opposite signs for the detuning, and the case with one limiting zero gap. Cross-checked the mean by Fourier integration of the rank formula. Added finite permutations with nonzero winding and a direct variance identity to test the signs and normalization. Further review made the real-center lattice rounding, conditional average and change of anchor explicit.
- An early heat diagnostic treated the two antipodal atoms at $|H|=2,\eta=1$ as a single atom. This changed its predicted cost. The corrected code uses the even-wrap weight and the two jumps of height one half. The finite sorting counts and analytic formula did not use that simplification. The three numerical sequences at their largest tested sizes still differ from the corresponding template predictions by about $0.047,0.088,-0.108$. Floating-point zero in an error column can mean underflow. The uniform rank proof supplies eventual feasibility.
- In the separate upper-bound calculation the initial trial $a=\log4$ gave an estimate about 1.112307. The choice $2\log(49/24)$ keeps the hyperbolic cosine rational and gives the smaller certified bound. No assertion of optimality follows.

## Scope

The proof is mathematical with independent finite checks. There is no proof-assistant verification or external review of this draft. The real and integer parameter infimum remains available for further quantitative optimization.
