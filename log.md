# Research record · 29 December 2026 (UTC)

- 03:02–03:04. Read [#11416](https://github.com/OpenRSI-Foundation/physics-commons/issues/11416), the [official entry](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/main/data/commons/p/4564.json), and checked the problem ID and related terms in the public issue tracker. The proposal lists a lower bound of 10, an exact 14-interval sequence and numerical evidence at 13. The control problem is also motivated by [West, Fong and Lidar](https://arxiv.org/abs/0908.4490). We use the proposal's sequence.
- 03:04–03:06. Grouped Pauli intervals by the four signs and compared primitive covariances conditional on the color. The sum of durations and low moments alone do not suffice. The extra word identities give a three-dimensional conditional covariance, singular in a color visited at most three times. This produced the first [restricted proof](pauli.md).
- 03:06–03:08. Replaced color conditioning by four quaternion-valued columns constant on each interval. A kernel relation across the first frame change singled out an input direction. The remaining gap involved a vector primitive with six edges. Numerical null-space experiments on equal, increasing and symmetric lengths suggested that oriented volume had a fixed sign. Those tests are exploratory only.
- 03:08–03:11. Expanded the minors over all positive lengths. Both coefficient lists were positive. A separate AI-assisted calculation used Hodge duals of two alternating forms and obtained an independent polynomial of strict negative sign. Combined the geometric obstruction with the closed-excursion argument, treating the possible triangular block by its signed area.
- 03:12–03:13. Ran `python -I -B verify.py` and `python -I -B alternate.py`. Both completed successfully. See [output](check_output.txt). The three expansions have 1800, 1017 and 1515 nonzero coefficients. The Pauli upper-bound check includes all 84 words.

This is a research summary of the work on the proof, not a raw transcript.

## Verification supplement

At 03:24–03:30 UTC the proof was reviewed against the official statement, with particular attention to the left quaternion action, the first relative rotation, the orientation of the determinant and the order of the bath letters. Added a second implementation by integer-grid Newton interpolation, checked by comparing every exponent and coefficient against the Python tables. All 4,332 entries agree. Ran the three commands in the README. The independent calculation shares the analytic inputs. No external expert approval is implied.

The [selected tool events](trace/session.jsonl) preserve the initial Pauli argument, numerical polygon tests, an unsuccessful JavaScript trial, two exact expansions and the proof as it developed. The original special-case note was later named pauli.md. Scope and omissions are in [the manifest](trace/manifest.json).
