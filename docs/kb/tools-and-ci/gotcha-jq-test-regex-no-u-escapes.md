---
id: tools-and-ci.gotcha-jq-test-regex-no-u-escapes
title: jq test() regex does not decode \uXXXX escapes; use explode code-point checks
kind: gotcha
area: tools-and-ci
topics: [shell, jq, ci-scripts]
sources: ["tools/llm-bench/replay/propose_config.sh", "tools/llm-bench/replay/ledger.sh", "tools/llm-bench/replay/tests/test-propose-config.sh", "#3893"]
paths: [tools/llm-bench/replay/propose_config.sh, tools/llm-bench/replay/ledger.sh, tools/llm-bench/replay/tests/test-propose-config.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-15 e9509bb4 kb-rsi-cards-1530
status: draft
---
**Symptom:** a control-character check written as a jq test() regex over \uXXXX escapes behaves wrongly on string fields. **What the repo shows:** tools/llm-bench/replay/propose_config.sh carries the comment that the control-character check uses explode to inspect code points directly because jq's Oniguruma does not decode \uXXXX inside test() regexes, and validates each allowlist knob with `(.knob | explode | any(. < 32 or . == 127)) | not`; tools/llm-bench/replay/ledger.sh checks ts_utc, config_hash and reason the same way with `explode | map(select(. < 32 or . == 127)) | length == 0`. tests/test-propose-config.sh's fail-ctrl-knob case feeds a knob written as the JSON escape `\u0001`, which parses to a real 0x01 byte, and expects rc 1 with "invalid allowlist line: 1". **Fix:** express control-character checks as code-point tests over explode, never as \uXXXX ranges inside a regex.
