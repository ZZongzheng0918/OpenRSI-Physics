# PC-6931 development record

This selected technical log uses UTC file times and run intervals on 27 December 2026. It documents artifacts, tests and corrections and omits private conversations. It is not a full session export.

## Question and method

[Which MHV on-shell diagrams admit facet-connected or good-facet geometries in G(2,n)?](https://openrsi.foundation/openrsi-physics/commons/p/PC-006931/)

Theorem 1 gives necessary and sufficient conditions for each existence question and for both simultaneously. It groups rooted acyclic orientations of each representative by prescribed triangle orders. A singleton group decides connectivity. Two directed distances after edge deletion test for exposed nonpole facets.

## Recorded milestones

* 03:53:48 — Saved the rooted graph and direct cyclic-word calculation.
* 03:57:39–03:58:00 — Saved the wall-test proof and axiom record.
* 03:58:37 — Saved enumeration histograms.
* 04:00:39–04:01:48 — Saved the manuscript and expanded the minimal-edge case.
* 04:02–04:05 — Added a nine-point demonstration. Corrected an exploratory list/set mismatch and turned the selected witness into direct path assertions. Built the expanded PDF at 04:04:40.
* 04:01–04:03 — Rechecked the first Lean file locally with the available Mathlib build.
* 04:05–04:07 — Replayed the independent Python checks with assertions enabled.
* 04:06:19 — Saved the additional compiler report for Root.lean.
* 04:08 — Updated the description of formal coverage and rebuilt the article.

## Review and limitations

See also the [technical record](TECHNICAL_LOG.md).
* The invariant in equation (66) of the source counts pairs with odd multiplicity. The adjacency graph uses all pairs. Numerator zeros can cancel poles, so the test uses the rational function.
* Lifts first align fractional parts by a degree-one increasing map. The uniqueness argument then uses directed reachability from the root twice.
* Both arcs must be removed. Equality in the distance inequality fails the strict wall test. The common-pair exception is resolved by the split-arc construction.
* In the nine-point input, deleting columns 1 and 5 gives a triangular determinant after reordering. It yields six nonpole edges. The witness script checks all six short path pairs and uniqueness of the rooted orientation. Its general determinant routine deletes columns 1 and 2, providing a second choice of minor.
* The rooted enumeration bound is per representative. The class search and determinant expansion can both be expensive.

## Verification scope

[Root.lean](formal/Root.lean) verifies uniqueness for aligned integer lifts and the rooted orientation argument given a gradient. The alignment and cycle spanning arguments are in the paper.

[Facet.lean](formal/Facet.lean) proves a strict path bound and the two wall tests with a strict interior point, distance potentials and attaining walks given. The full geometric realization, earlier equivalence theorem and classification remain on paper.

See [the manuscript](submission/PC-6931.pdf) for the proofs and references and [the reproduction guide](README.md) for commands, local outputs and software.
