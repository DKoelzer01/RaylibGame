---
id: tools-and-ci.gotcha-quoted-glob-cleanup-leaks
title: A quoted glob in fixture cleanup silently leaks state between cases
kind: gotcha
area: tools-and-ci
topics: [shell, ci-scripts, tests]
sources: ["tools/llm-bench/replay/tests/test-run-round.sh", "#3893"]
paths: [tools/llm-bench/replay/tests/test-run-round.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-15 e9509bb4 kb-rsi-cards-1530
status: draft
---
**Symptom:** in a bash fixture test, one case's leftover files change the next case's values: a case expecting different outputs gets identical ones, or a value read from a counter-indexed file comes back stale. **Cause:** a per-case cleanup written as `rm -f "$tmp/count-*"` keeps the wildcard inside the double quotes, so it never expands; rm -f then suppresses the missing-file error and the stale files survive into the next case. **Fix:** put the glob outside the quotes, as tools/llm-bench/replay/tests/test-run-round.sh does before every case: `rm -f "$tmp"/count-* "$tmp/out.json"`. That test's stub bench keeps one counter file per prompt under $STUB_TMP and increments it across runs, so each case must reset the counters and the output file, or the second case reads its starting count from the first case's files.
