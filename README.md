# Exact process fidelity from incomplete probes

Zongzheng Zhang · Tsinghua University · [Physics Commons PC-15824](https://openrsi.foundation/openrsi-physics/commons/p/PC-015824/)

[Paper](submission/PC-15824.pdf) · [TeX source](src/main.tex) · [Technical log and review](log.md) · [Verification](check_output.txt)

A finite sign test in the input projectors, averaging weights and exact observations decides constancy of the process fidelity. It applies to singular compatible sets. The proof uses a rank bound, a two-parameter polynomial and two real trace signatures. It eliminates all channel variables before the final comparison.

The contraction formula recovers the forced value by a limit. The planar qubit theorem gives the entire interval using a two-by-two loss matrix. For example, measuring losses 8/25, 9/50 and 1/100 on the two coordinate axes and their positive diagonal forces process fidelity 1/2. Three losses of 1/4 instead give the interval [1/2, 3/4].

The general calculation uses matrices of order 5^(4 d² r) with r bounded in Section 2. This is an exact characterization with a very large worst-case cost. The small tests do not construct these full matrices. For arbitrary real data the formula presupposes exact sign comparisons.

This builds on Qingyun Qian's [partial result](https://github.com/OpenRSI-Foundation/physics-commons/issues/6515) and addresses the [request for a direct criterion](https://github.com/OpenRSI-Foundation/physics-commons/issues/6515#issuecomment-8034698645). The manuscript cites the earlier facial reduction and separates it from the input-only formula.

## Reproduce the checks

Run from the repository root with Python 3.12. The default replay uses only the standard library, verifies the SHA-256 manifest and runs the tests with assertions enabled.

```sh
python -I -B reproduce.py
```

[Exact replay](checks/exact.py) checks four planar fibers with 44 samples including repeats, four small Hermite sign tests and five moment suites. See [recorded output](records/exact.txt). The sign tests use a reduced single-variable problem to check the ordering and characteristic signs.

## Formal scope

[Planar.lean](formal/Planar.lean) proves the three-by-three positive semidefinite completion, the sharp interval and the singleton condition given compatibility. It also verifies both numerical examples in these coordinates.

[Fidelity.lean](formal/Fidelity.lean) proves the compactness and nested penalty equivalence for real factor equations and a weighted Gram identity. The correspondence with complex channels, rank bound, Hermite algebra, the moment formula and the Kraus argument remain written mathematics.

From an existing Mathlib project with the Lean 4.35.0 toolchain and matching built dependencies, substitute the absolute path to this checkout.

```sh
lake env lean /path/to/repo/formal/Fidelity.lean
lake env lean /path/to/repo/formal/Planar.lean
```

Read [first compiler report](records/lean.txt) and [second compiler report](records/planar-lean.txt). The 26 proved declarations are supplementary. The complete written solution is submitted for independent expert review. No official automated checker is listed.

To rebuild the article, use `tectonic src/main.tex`. The archived PDF was built with a separate output directory. File hashes identify this particular build.

## Credit and terms

The manuscript cites the problem and sources used. OpenAI GPT-6 in Codex assisted with research, computation, drafting and verification. The log contains technical milestones and checks. It is not a complete session export.

Original prose and data are provided under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), and original code under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Linked works retain their respective terms.
