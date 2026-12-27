# PC-1363 · Technical research log

UTC, 27 December 2026. This is a timestamped technical summary, not a complete agent session. It documents provenance, checks and limitations and does not establish eligibility for a grade requiring a full trajectory.

- **03:20–03:24** · Screened the public problem and contribution catalogs. Cross-checked live GitHub entries. Set aside a sandpile problem after identifying a new full claim. Read [PC-1363](https://openrsi.foundation/openrsi-physics/commons/p/PC-001363/), [#237](https://github.com/OpenRSI-Foundation/physics-commons/issues/237) and [#2062](https://github.com/OpenRSI-Foundation/physics-commons/issues/2062). Confirmed that the registered benchmark is narrower than the clarified question.
- **03:24–03:28** · Checked the authorized official task and the pinned source and attribution terms for #237. Compared the row convention of the prior formalization with the column convention of the paper. Started the original comparator in the matching Lean 4.35.0 environment. The accepted baseline theorem was subsequently reproduced in 288 seconds. Its code and achievement belong to Ruogu Li.
- **03:25–03:30** · Compared empirical multi-copy approximation with a quadratic lift of total variation. The latter permits fixed two-copy dynamics. Checked the strict positivity condition at simplex boundaries, zero holding time, the full-support requirement and unbounded generator images. Consulted references on moment tests and real algebraic geometry cited in the paper. A first sign convention for the middle population was corrected by expanding the fast projection and checking against the exact transition map. The positive coefficient at unit rotation is the initial middle population minus the block-equilibrated middle population.
- **03:30–03:36** · Computed exact rational certificates and wrote the independent argument. The direct time was log 2 and an earlier protocol attained the tolerance by log(105/53). Two broad trial weight choices did not certify a gain. The weight with both exponents six yielded ceilings (4677,4728,102) in units of 1/100000. An independent review checked the sharpness example, spectral lift, clipping estimate and finite decision assumptions.
- **03:36–03:40** · Tested the rational algebra and 9 root configurations plus 5 continuous-family decisions. Compared block exponentials with quadrature and checked both copies use the same labels. The largest observed discrepancy was 1.67e-16. Completed a separate Lean proof of the localization argument and combined strict criterion. Verified all four declarations with the three standard axioms listed in records/lean.txt.
- **03:40–03:43** · Rebuilt the 10-page paper with Tectonic and inspected its output with Poppler. Replayed all three Python programs, recompiled the supplementary proof and compared the fixed-bath file with the upstream Git blob. Prepared the reproducibility package and a separate public preview. The official checker only validates the previous fixed-bath result.

## Revision for [the review of #10149](https://github.com/OpenRSI-Foundation/physics-commons/issues/10149#issuecomment-8118787492)

- **13:27–13:33 UTC** · Narrowed the claim to a partial result. Checked the hypotheses of Lasserre, Theorem 3.2 and Lafferriere, Pappas and Yovine, Corollary 3.10 and the following paragraph. Added the characteristic-polynomial argument for constant spectrum and a proof ruling out a uniform degree cutoff for the fixed sampling law in Section 7. The latter uses uncompressed coordinates and controls the entire numerator space to allow rank changes. Rebuilt and inspected the ten pages. Verified that both Lean files retain their original hashes.

## Commands

```text
python -I -B checks/exact.py
python -I -B checks/decision.py
python -I -B checks/overlaps.py
python -I -B reproduce.py
lake env lean /path/to/formal/Localization.lean
tectonic --outdir build src/main.tex
pdftotext -layout build/main.pdf build/main.txt
pdftoppm -scale-to 690 -png build/main.pdf build/page
python -I -B /task/check.py /task/submission
```

The Lean command uses a Mathlib 4.35.0 environment. Locally the compiler was invoked with the cached Mathlib libraries on LEAN_PATH. The final command requires the authorized original task layout. Its downloaded files stay outside the published tree.

## Replayed baseline hashes (SHA-256)

- Solution.lean · 64dac86c6ca74eba331abb27e4d8065fe58acdf6a9fb2fc02bf744562e059e58
- Challenge.lean · 6904a656bafa285f90b4888ff92c29bc66bfd0b486a0763927ea3090935b0a32
- Checker · 44d6efa50683517d92a59763e8ae45c89d970cb77d75ae9979cee0cfd44122b6
