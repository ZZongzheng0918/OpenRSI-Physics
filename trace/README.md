# Scope of the research trace

[events.jsonl](events.jsonl) is a selected, redacted export of the PC-90024 Codex research sessions. It contains 93 records including 64 shell commands with captured outputs and exit codes, metadata for selected public-source tools and progress updates in Chinese. Some interface outputs were truncated. Concurrent work can be listed in completion order. An exit code may reflect a final pipeline step.

Account details, local paths, session identifiers, unrelated projects, environment setup, personal messages and most editing and packaging operations are omitted. Commands are excerpts. Windows shell wrapper quoting has been simplified, the common setup prefix removed, and some paths replaced by PROJECT, WORK or HOME. Variables such as $py and $zig refer to the Python interpreter and Zig driver. Earlier experiments refer to working files outside the release. A few paths changed for the final repository layout. See the [log](../log.md) for the missing-factor correction and discarded experiments.

The trace is for provenance. The [mathematical proof](../proof.md), four frozen witnesses and [replay script](../verify_all.py) define the final result. Use the [reproduction instructions](../README.md) to check it.
