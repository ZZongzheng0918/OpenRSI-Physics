# Finite mirror realizations of optical maps

Zongzheng Zhang · Tsinghua University · [Physics Commons PC-13209](https://openrsi.foundation/openrsi-physics/commons/p/PC-013209/)

[Paper](submission/PC-13209.pdf) · [TeX source](src/main.tex) · [Review and development log](log.md) · [Verification summary](check_output.txt)

Theorem 1 gives a differential condition for a k-mirror product on a prescribed open ray domain. Theorem 2 removes the auxiliary smooth fields using a hierarchy of finite real polynomial feasibility tests with common integer bounds. Taking the union over finite lengths gives the requested characterization.

For two separated reflections a primitive of the endpoint action and a projective linear system reduce the local search to two scalar constants. A jet bound excludes a specific analytic family at every finite length. A second smooth example has the full central jet of a plane reflection while failing on every neighborhood.

The general criterion involves the existence of sequences of integer bounds. It gives no finite stopping guarantee. The two-constant test assumes a nonzero intervening flight. The paper separates line-map composition, strictly forward flights and additional visibility conditions for installed patches.

## Reproduction

Use Python 3.12 from this checkout with no additional packages. This verifies the SHA-256 manifest and reruns all Python checks against the archived output.

```sh
python -I -B reproduce.py
```

[optics.py](checks/optics.py) verifies 313 rational transverse configurations in dimensions two to five, including signed flights and parallel or antiparallel endpoints. It differentiates impacts on two fixed planes independently and compares with the one-form equation. It also checks the jet arithmetic at twenty dimension and length combinations. See [the record](records/optics.txt).

## Lean supplement

Sixteen Lean theorems verify vector identities, impact parameters, the invariant quadratic expression, the first variation and the last tangency implication for curves. The global embedding, compactness, transport, jet obstruction and smooth germ construction are written arguments.

Use Lean 4.35.0 from a matching Mathlib build. Replace the path below with the absolute path of this checkout.

```sh
lake env lean -DwarningAsError=true /path/to/repo/formal/Reflection.lean
```

The [independent compiler output](records/independent-lean.txt) includes file hashes and the axiom report for each theorem. The problem has expert review. No end-to-end automated verification is claimed. The article can be built with `tectonic src/main.tex`. The manifest identifies the archived PDF build.

## Credit and licensing

Citations and prior work are in the paper. OpenAI GPT-6 in Codex assisted with research, drafting, computation and review. The log records technical milestones and checks. A complete session export is not included.

Original prose and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) and original code under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Linked works keep their own terms.
