---
id: tools-and-ci.test-map-rsi-replay
title: "tools/llm-bench/replay: script conventions and the bash tests that guard them"
kind: test-map
area: tools-and-ci
topics: [llm-bench, replay, rsi, tests]
sources: [tools/llm-bench/replay/gate.sh, tools/llm-bench/replay/tests/test-gate.sh, "#4220"]
paths: [tools/llm-bench/replay/]
confidence: code-verified
supersedes: []
verified: 2026-12-22 83a98d1e kb-review-coordinator-6
status: draft
---
The replay scripts (RSI loop A) are bash with jq and awk; float math is done in awk or jq, no bc. Exit codes carry meaning (gate.sh: 0 = a keep or rollback verdict, 2 = usage, missing file or invalid row).

Tests are standalone fixture scripts, tools/llm-bench/replay/tests/test-<name>.sh: a mktemp dir removed by a trap, exit status 0 only when nothing failed, mostly with `ok <name>` / `FAIL <name>` lines (test-loop-a.sh prints only failed asserts and a final `ok=N fail=M`). No CI workflow or build target names them: run `bash tools/llm-bench/replay/tests/test-<name>.sh` by hand after changing a script.

Related: tools-and-ci.contract-rsi-loop-a-round-semantics, tools-and-ci.contract-propose-config-stdout-row.
