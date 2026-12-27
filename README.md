# When does an auxiliary bath save time?

**Zongzheng Zhang · Tsinghua University**  
[Physics Commons PC-1363](https://openrsi.foundation/openrsi-physics/commons/p/PC-001363/) · [Partial result](submission/auxiliary-baths.pdf) · [TeX](src/main.tex) · [Audit](AUDIT.md) · [Technical log](log.md)

A colder bath before heating, or a hotter bath before cooling, can sometimes save total elapsed time. How can we decide if any accessible auxiliary bath will work without solving a separate time problem for every temperature?

**Scope of the submission.** These **partial results** address the family-wide question in [#2062](https://github.com/OpenRSI-Foundation/physics-commons/issues/2062). This is a claim for independent review. The official comparator covers the earlier fixed-bath milestone only. Its passing [JSON](check_output.txt) comes from a replay of **Ruogu Li's unchanged [#237](https://github.com/OpenRSI-Foundation/physics-commons/issues/237) proof**. Credit for the milestone belongs to Li. See [attribution and license](NOTICE.md).

## What is proved here

- **Theorem 2** reformulates Lemma 1 using [Lasserre’s localizing-matrix positivity test, Theorem 3.2](https://arxiv.org/pdf/1009.0125#page=5). At each polynomial degree form one symmetric matrix from integrated one- and two-copy transition overlaps. Speedup occurs exactly if some degree has a positive eigenvalue. The copies share their bath and time. The matrices also recover the infimum of total variation at the direct deadline. This requires integrals over the full family. Excluding acceleration by this criterion takes all degrees. Section 7 proves the lack of a uniform cutoff even for a fixed uniform sampling law on a three-state example.
- **Section 3** gives block exponential formulas and finite witnesses using raw moments of the generators. These require access to family-level data. A finite positive witness does not put a fixed upper bound on the degree needed to decide every case.
- **Theorem 4** gives a terminating yes/no test, including ties, for semialgebraically specified families with a fixed finite palette of commensurate rates and exact algebraic data. The spectrum is constant on each connected continuously parametrized family because the characteristic polynomial can take only finitely many values. The proof applies [Lafferriere, Pappas and Yovine’s reachability method](https://doi.org/10.1006/jsco.2001.0472) to two successive flows under a shared deadline. For variable rates the margin method needs effective compactness, computable data and finite nets, the direct residual zero pattern with lower bounds on the other magnitudes, and a nonzero margin to guarantee termination.
- **Proposition 5** excludes acceleration for an order-preserving final evolution, whatever the allowed reversible auxiliary dynamics.
- **Proposition 6 and Theorem 7** give a three-state continuum with an exactly testable overlap threshold and show why arbitrary analytic point access cannot suffice. The spectrum stays fixed throughout. The direct time in one example is log 2. A protocol including the auxiliary stage enters by log(105/53). A second proof uses an integral over the entire rectangle of allowed parameters.

## How to check

Run `python -I -B reproduce.py` from a clean checkout for the manifest and the two exact tests. Python 3.12 was used. The exact checks need only the standard library. Run `python -I -B checks/overlaps.py` separately with NumPy and SciPy for the independent floating-point checks. See [recorded output](records/). To typeset, create a build directory and run `tectonic --outdir build src/main.tex`. The result is `build/main.pdf`.

### New Lean supplement

[formal/Localization.lean](formal/Localization.lean) proves the weighted l1 identity, the concentration estimate, the localized integral equivalence and their combined strict l1 criterion for a bounded continuous residual family on a bounded metric space with full-support finite measure. In the paper these residuals are continuous in matrix and time coordinates even if the temperature parametrization is discontinuous. Scale the coordinate metric to diameter at most one.

For a Mathlib v4.35.0 environment (revision `56a005855ea17e0b0958f73ec801ae140b0a1679`), run `lake env lean /absolute/path/to/formal/Localization.lean` from that environment. [Local verification](records/lean.txt) lists the four results and their axiom dependencies. This file is independent of Li's formalization. The Markov reduction, matrix realization, finite algorithms and examples are established in the paper.

### Earlier comparator target

[submission/Solution.lean](submission/Solution.lean) is the unmodified upstream file, provided under Apache-2.0 for reproduction. The official task has no checker for the newly clarified family question. The registered test only looks for the theorem `speedup_iff_threshold_midpoint`. Authorized users can run the original PC-001363 checker on `submission/` in the prescribed environment. No private task files or credentials are included.

## License and assistance

New text and data are [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). New code is [Apache-2.0](LICENSES/Apache-2.0.txt). See [NOTICE](NOTICE.md) for upstream authorship and terms. OpenAI Codex assisted in research, drafting, code and review. A technical log is provided. It is not a full session transcript.
