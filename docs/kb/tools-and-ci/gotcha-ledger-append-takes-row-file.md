---
id: tools-and-ci.gotcha-ledger-append-takes-row-file
title: ledger.sh append takes the row as a file-path argument, never on stdin
kind: gotcha
area: tools-and-ci
topics: [shell, ci-scripts, rsi-replay]
sources: ["tools/llm-bench/replay/ledger.sh", "tools/llm-bench/replay/tests/test-ledger.sh", "#4220", "#3893"]
paths: [tools/llm-bench/replay/ledger.sh, tools/llm-bench/replay/tests/test-ledger.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-15 e9509bb4 kb-rsi-cards-1530
status: draft
---
**Symptom:** a ledger append case fails with the usage line even though the row JSON looks valid. **Cause:** tools/llm-bench/replay/ledger.sh's append subcommand takes the row as a FILE PATH argument, never on stdin: dispatch requires exactly two arguments (state dir and row file), and cmd_append rejects an unreadable path, then validates the row by reading that file with jq; a caller that pipes the row in (for example with a herestring) passes one argument and hits the usage exit. tests/test-ledger.sh always passes a row file path, as in `bash "$LEDGER" append "$dir" "$tmp/r1.json"`. **Fix:** write the row to a temp file and pass its path. The other subcommands keep their own arity: caps takes four arguments (state dir, max rounds, max hours, start UTC) and summary takes one.
