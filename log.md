# PC-2714 · Technical work log

Times are UTC. This is a technical summary of the revision and selected earlier provenance, without a full session export. It records reproducible actions and findings. It does not establish eligibility for a review tier requiring a complete trajectory.

- **2026-12-23** · Date on the [consolidated note 64](https://github.com/ZZongzheng0918/pc-2714-thermal-light-cones/blob/6911732db5ee5d96f48d05341f1692bffc3759d1/research/v64/output/pdf/velocity-v64.pdf). Its Theorem 1 combined entropy transport, interpolation of small thermal powers and spatial summation. Earlier [issue 935](https://github.com/OpenRSI-Foundation/physics-commons/issues/935) supplies the baseline. The comparison uses equivalent logarithms.
- **2026-12-27, before 03:06** · Read the [maintainer's comment](https://github.com/OpenRSI-Foundation/physics-commons/issues/935#issuecomment-8102947588), checked the original theorem against the pinned source and split the review across the local estimates, delay induction, and final exponent and radius choices. The paper now states the quantifiers explicitly and isolates the contribution of Theorem 1. Removed the separate estimate and supplemental tree application from the review target. Expanded the delayed atom, prefix cancellation, long-time restarts and threshold budgets. The earlier accepted result and the new theorem have different review status.
- **03:06–03:09** · Typeset the separate paper with Tectonic, checked the log, extracted the text and rendered the pages using Poppler. The first layout isolated the end of the contents and a final reference. Adjusted pagination and added a dependency guide. The resulting paper has 43 pages. Ran the original task checker on the submission directory. It returned `valid=false` for missing `submission/Solution.lean`. Only a written partial result is supplied. Ran `python -I -B checks/regression.py` on five archived datasets. All 389 rows reproduced within the specified tolerances.
- **03:09–03:11** · Ran `python -I -B checks/independent.py` with exact fractions. All 8,553 tested delay layers passed. The cap inequality attains equality twice at the base. A strict version would fail. Seven critical parameter choices and 2,004 subcritical choices passed. Omitting the static correction failed a two-dimensional projection test. A divergent scalar function ruled out the proposed inference from all positive exponents to zero. These are checks of reasoning steps, not physical counterexamples.
- **03:12** · Prepared [audit notes](AUDIT.md), a manifest and a read-only reproduction driver. The driver invokes both test programs. No gated task sources, credentials or raw conversation data are included.

## Reproduction commands

```text
python -I -B reproduce.py
mkdir build
tectonic --outdir build src/main.tex
pdftotext -layout build/main.pdf build/main.txt
pdftoppm -scale-to 690 -png build/main.pdf build/page
python /path/to/official/check.py submission
```

The last command requires an authorized local copy of the task. It is separate from the diagnostic driver. See [check_output.txt](check_output.txt) for the verdict returned on Windows.
