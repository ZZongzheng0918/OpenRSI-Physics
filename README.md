# PC-91293 · The minimum is 21 outcomes

Zongzheng Zhang · Tsinghua University

**Proposed full solution for review.** No positive weighted complex projective 3-design on 20 distinct rays in ℂ³ exists. Together with the known 21-ray configuration, this sets the minimum number of distinct guesses for optimal estimation from three identical pure qutrits at 21. The result allows unequal weights and imposes no symmetry on the rays.

- [Proof](proof.md) · [Verification script](verify.py) · [Expected output](check_output.txt) · [Research log](log.md)
- [Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091293/) · [Huai-Ming Yu's proposal #11306](https://github.com/OpenRSI-Foundation/physics-commons/issues/11306)

The lower bound uses a complementary projection of rank at most two. Tensoring its vectors with the original qutrits produces a real Gram matrix. A determinant of bidegree (2,1) then forces a tensor product factorization inconsistent with the Haar second moment. A separate counting argument covers all rays where the complementary vector vanishes.

## Reproduction

Run from this directory in Python 3.7 or later with the standard library.

```sh
python -I -B verify.py
```

The script uses exact rational arithmetic, including pairs of rationals for the cube roots of unity. It checks the reproducing kernel, the mass contradictions for two saturated weights, the last scalar inequalities and every third-moment entry of the 21-ray example. The linear-algebra proof in Sections 3 and 4 is analytic. The script supplies independent arithmetic checks. The problem is designated for expert review, and no formal or external expert verification is claimed.

## Attribution

The optimization problem appears in [Acín, Latorre and Pascual](https://arxiv.org/abs/quant-ph/9904056). The 21-ray upper bound is from [Bilyk et al., §5.2.11](https://arxiv.org/pdf/1908.00885#page=28). The projection kernel and prior discussion of the 19-ray case are from [#11306](https://github.com/OpenRSI-Foundation/physics-commons/issues/11306). The proof here treats all sizes through 20 at once. OpenAI Codex assisted with derivation, verification and writing.
