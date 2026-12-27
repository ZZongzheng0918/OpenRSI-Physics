# Recognizing facet connectivity and pole support of MHV triplet geometries

Zongzheng Zhang · Tsinghua University · [Physics Commons PC-6931](https://openrsi.foundation/openrsi-physics/commons/p/PC-006931/)

[Paper](submission/PC-6931.pdf) · [TeX source](src/main.tex) · [Technical log and review](log.md) · [Verification](check_output.txt)

Theorem 1 gives necessary and sufficient conditions for each existence question and for both simultaneously. It groups rooted acyclic orientations of each representative by prescribed triangle orders. A singleton group decides connectivity. Two directed distances after edge deletion test for exposed nonpole facets.

A lift to real heights realizes the allowed gluings simultaneously. The proof treats the special case in which every triple shares a pair. It uses the nonvanishing and equivalence results of [Lisitsyn et al.](https://arxiv.org/abs/2512.25005v1). The tests concern codimension one. The per-representative search bound excludes the cost of generating the equivalence class and computing poles.

For the nine-point example use the original triples, reverse only 137 relative to increasing cyclic order, and take root 1. The order 127389456 then realizes both properties. Page 7 gives an explicit proof with six pairs of paths.

## Reproduce the checks

Run from the repository root with Python 3.12. The default replay uses only the standard library, verifies the SHA-256 manifest and runs the tests with assertions enabled.

```sh
python -I -B reproduce.py
```

[Graph and cell comparison](checks/verify.py) regenerates 53 labelled representatives of seven inputs, comparing component counts and nonpole labels with direct enumeration of cyclic words. The two approaches share the pole routine. The [histograms](records/examples.txt) count labelled representatives without identifying opposite signatures. [Witness check](checks/witness.py) verifies the hand example and [its distances](records/witness.txt).

## Formal scope

[Root.lean](formal/Root.lean) verifies uniqueness for aligned integer lifts and the rooted orientation argument given a gradient. The alignment and cycle spanning arguments are in the paper.

[Facet.lean](formal/Facet.lean) proves a strict path bound and the two wall tests with a strict interior point, distance potentials and attaining walks given. The full geometric realization, earlier equivalence theorem and classification remain on paper.

From an existing Mathlib project with the Lean 4.35.0 toolchain and matching built dependencies, substitute the absolute path to this checkout.

```sh
lake env lean /path/to/repo/formal/Facet.lean
lake env lean /path/to/repo/formal/Root.lean
```

Read [first compiler report](records/lean.txt) and [second compiler report](records/root-lean.txt). The 7 proved declarations are supplementary. The complete written solution is submitted for independent expert review. No official automated checker is listed.

To rebuild the article, use `tectonic src/main.tex`. The archived PDF was built with a separate output directory. File hashes identify this particular build.

## Credit and terms

The manuscript cites the problem and sources used. OpenAI GPT-6 in Codex assisted with research, computation, drafting and verification. The log contains technical milestones and checks. It is not a complete session export.

Original prose and data are provided under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), and original code under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Linked works retain their respective terms.
