# PC-91374 session evidence

[Original events, redacted](session.jsonl) · [UTC timestamps](timestamps.tsv) · [Scope and omissions](manifest.json) · [Consistency check](verify.py)

This index was prepared for [the review request on #14575](https://github.com/OpenRSI-Foundation/physics-commons/issues/14575#issuecomment-8217136537). The event file contains **selected original session records**, including tool inputs and their actual outputs. The index and the consistency check were written afterwards. They are separate from the events. The earlier [retrospective log](https://github.com/ZZongzheng0918/OpenRSI-Physics/blob/3eca9035b73c64462a35aaf9d5c8911078047892/trace/session.jsonl) remains available at the original revision.

## Finding the construction

Each line number in the JSONL file is its event number. All times below are UTC on 30 December 2026. The recorded time of a write tells us when the formula was put in the session. It does not timestamp the first moment of discovery.

| Events | What to inspect |
| --- | --- |
| [25–53](session.jsonl#L25-L53) | The preliminary work reaches a variational description. The report in 53 explicitly leaves the sharp formula open for three or more phases. Events 29–34 retain a failed finite assertion, its revision and the result. |
| [54–70](session.jsonl#L54-L70) | The request for the analytic exponent, the restart from three phases and consultation of the proposal and earlier bounds. The source references remain visible. Long excerpts are omitted. |
| [71](session.jsonl#L71) at 02:36:52.320 | The progress message identifies the two design constraints. Keep the frequencies of each arm nonnegative and fix their sum to the photon budget. The normalization and the uniform bound on drifts remain to be checked. |
| [72–73](session.jsonl#L72-L73) at 02:37:10.737 | The actual write of §§1–3. Search inside 72 for **A boundary window from one factor per arm**. It defines the analytic factors for the reference and the signals, integrates the shifted product at frequency T and derives (1) and (2). |
| [76–80](session.jsonl#L76-L80) at 02:37:54.755 | The next write gives the normalization estimate by shifting the contour and proves the passage to integer occupations in §§4–5. The independent read in 80 records the draft before the next edit. |
| [83–84](session.jsonl#L83-L84) at 02:38:48.721 | Two insertions spell out the quotient and remainder encoding for a parallel occupation register and the Gaussian normalization constant. The later [read in 124](session.jsonl#L124) records the resulting text. |
| [87–98](session.jsonl#L87-L98) | Exact finite checks and a floating-point illustration. |
| [99–131](session.jsonl#L99-L131) | Independent construction on circles and review. In 118–119 an unsupported small-sample expectation fails and the diagnostic is changed to test the actual silence requirement. The rerun is in 126. The asymptotic proof does not rely on that diagnostic. |

The signal intervals all have half-width cot(u), while the reference interval has half-width tan(du). Their half-widths add to the drift threshold in scaled coordinates. At least one signal interval then misses the reference for every drift beyond the threshold. Analyticity in the upper half-plane supplies one-sided Fourier support. Taking the common Fourier coefficient fixes total frequency. These three properties explain the choice in event 72. This paragraph is a guide to the recorded derivation.

## How to check the correspondence

Run `python -I -B trace/verify.py` from a checkout of this revision with Python 3.10 or later. The script reads the captured code as plain text, pairs the 60 calls with their 60 results, checks event ordering and compares five recovered files with the checkout, normalizing CRLF to LF. It checks both independent reads of the manuscript. It never executes the recorded commands. The SHA-256 of the [main proof](../phases18/solution.md) in UTF-8 with LF line endings is `ae79b476d0c79c4a302b01a110e0d0b83b44d74c8a81ec9453a164505c685a64`.

The clock and event provenance are reported from the saved sessions. File comparisons establish correspondence with the submitted text. They provide no independent clock attestation or mathematical certification.

## Scope

Four session streams are interleaved by their original event times. The main stream contributes only task-specific messages or excerpts. Three research streams cover preliminary work, construction and independent review. Earlier events in the first stream precede the later request in 54. Labels identify streams and pair tool records without exposing account or machine identifiers. The text of tool records may contain redactions and is unsuitable for direct execution. Some contemporaneous messages are in Chinese. The timestamp table retains the fractional seconds that the whole-second trace format drops. See the manifest for omissions. This is a selected export, with no reconstructed dialogue or newly generated replay output inserted into the event file.
