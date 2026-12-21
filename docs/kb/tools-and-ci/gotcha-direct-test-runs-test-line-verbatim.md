---
id: tools-and-ci.gotcha-direct-test-runs-test-line-verbatim
title: "A direct delegate's ## Test runs verbatim as one bash line: prose fails, and the command is stored server-side"
kind: gotcha
area: tools-and-ci
topics: [delegates, direct, test-cmd]
sources: [docs/delegates/protocol.md, "run uib-3534-maplive-walltime tries 1-4", "#3893"]
paths: [docs/delegates/protocol.md]
confidence: session-claim
supersedes: []
verified: 2026-12-17 d1cae81e lw23-kb-card-1598
status: draft
---
A `kind: direct` envelope's `## Test` is the command that direct_test must run (docs/delegates/protocol.md, the direct row), and direct_test executes it verbatim as one bash line. Prose in that slot - instructions, notes, text with parentheses - fails instantly with a bash syntax error (`syntax error near unexpected token`) on every try, before any build result matters. The command is stored server-side when the run launches: editing the run folder's out/ENVELOPE.md or adding out/test_cmd.txt does not change it across tries; only the coordinator can fix the value and relaunch. What to do: put the exact runnable shell command in `## Test` and keep notes elsewhere in the envelope. (The server-side copy is observed run behaviour, not documented in the repo; unverified against the server code.)

Calling `direct_test` again with the same name after a pass re-runs build + test and burns another of the 5 tries; the result has only `output_tail`, not per-check lines or results.json. Plan re-runs inside the budget and infer check/SKIP counts from the scenario source plus log evidence (e.g. "connection ... left" lines), stating the limitation in the report.
