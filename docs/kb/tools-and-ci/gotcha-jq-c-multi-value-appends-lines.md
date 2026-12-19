---
id: tools-and-ci.gotcha-jq-c-multi-value-appends-lines
title: "jq -c '.' appends multi-value JSON files as several lines"
kind: gotcha
area: tools-and-ci
topics: [shell, jq, rsi-replay]
sources: ["tools/llm-bench/replay/ledger.sh", "#3893"]
paths: [tools/llm-bench/replay/ledger.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-15 81c9f940 kb-tools-cards-3893q
status: draft
---
**Symptom:** a JSONL append adds several lines for one row file. **Cause:** jq accepts a stream of top-level JSON values: `jq -c '.' "$row_file"` on a file holding two objects emits two lines, breaking one-record-per-line; per-field `jq -e` checks pass because each field is inspected independently of the value count. **What the repo shows:** tools/llm-bench/replay/ledger.sh's cmd_append guards first - `jq -s 'length' "$row_file"` must exit 0 and equal 1, else it exits 1 with "expected exactly one JSON object" - then builds the emitted line field by field with `jq -nc --arg`/`--argjson` bindings, never re-emitting the parsed document. **Fix:** guard a jq-based JSONL append with the `jq -s 'length'` == 1 check and build lines with jq -nc --arg/--argjson.
