# PC-6931 technical record

This file records the methods and reproducible checks of the submission. It is a technical summary prepared with AI assistance and contains no private chat transcript.

## Scope and inputs

The Physics Commons catalog lists PC-006931 as expert-reviewed. The question concerns existence of an orientation of some equivalent labelled set of MHV triples for each of two properties. It asks about codimension one. The manuscript also tests whether both can hold for the same choice. No official automated full-problem check is claimed.

The input conventions, determinant, nonvanishing criterion, sphere-move equivalence and cell model come from [Lisitsyn, Oktem, Sherman-Bennett and Trnka](https://arxiv.org/abs/2512.25005v1), especially equations (42), (49), (62), Theorem 3 and Section 5. The classical toric background is [Develin, Macauley and Reiner](https://arxiv.org/abs/1211.4247) and [Catania](https://arxiv.org/abs/2409.04907). The diagram criteria group rooted orientations by triangle signatures and test exposed nonpole edges by shortest paths.

## Checks and possible failure modes

1. Distinguish the odd-pair graph of the equivalence class from the full pair graph of a representative. The code regenerates the latter and recomputes the determinant pole labels for every representative. Polynomial division is repeated exactly to handle deleted columns and cancellations.
2. The cyclic cut can move across a swap. The proof uses heights and fixes a root and its neighbor as positive anchors. A reversal combined with a swap can preserve the prescribed orders only for a pair in every triple. A separate split-arc witness resolves that case for both existence questions.
3. Test both walls after removing both directed arcs of the edge. At equality in the shortest distance test there is no exposed wall with all other inequalities strict.
4. Compare graph predictions with explicit permutations and breadth-first search through all allowed adjacent swaps, including wrap-around. Compare full dictionaries of component counts and null labels across signatures. The two computations share a pole routine, so the comparison does not independently validate the determinant formula. Results for common-pair examples tabulate ordinary swap counts. Their existence conclusion uses a separate proof.
5. The proof is uniform in n. The seven finite inputs include positive and negative cases. Results are recorded in [examples.txt](records/examples.txt).

## Reproduction

Run from the repository root on Python 3 with the standard library and assertions enabled.

```sh
python -I -B checks/verify.py
```

In a Lean 4.35.0 Mathlib project with the matching prebuilt libraries, run the following command using the path to this repository.

```sh
lake env lean /path/to/repository/formal/Facet.lean
```

Local execution used the Lean executable and LEAN_PATH pointing to the available Mathlib build and its dependencies. The toolchain file specified leanprover/lean4:v4.35.0. See [lean.txt](records/lean.txt) for the checked declarations and axioms. This proves the walk bound, strict wall criterion and paired negation given weak distance potentials, realizing paths and an interior point. The remaining arguments are in the manuscript.

Build the article with `tectonic src/main.tex`. All references are included in the source.
