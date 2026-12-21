---
id: tools-and-ci.gotcha-wordcount-test-cmd-empty-output
title: "A whole-file word-count bound in a docs chunk's test_cmd fails with empty output; record each test_cmd in the report at queue time"
kind: gotcha
area: tools-and-ci
topics: [code_worker, test_cmd, kb, delegates]
sources: ["tools/llm-bench/bin/testcmd.sh", "docs/delegates/protocol.md", "job 20261215-080158635-acf3", "job 20261215-081553381-59f0", "#4405", "#3893"]
paths: [tools/llm-bench/bin/testcmd.sh, docs/delegates/protocol.md]
confidence: session-claim
supersedes: []
verified: 2026-12-15 356cdacc kb-wordcount-empty-3893-ah
status: draft
---
A docs-only chunk's shell test_cmd that bounds a whole file's word count can fail with an empty test_output_tail. tools/llm-bench/bin/testcmd.sh runs the command under bash -c and the status tail is the tail of the test log only; grep -q and test print nothing, so a failing clause in an && chain exits 1 silently. Empty output plus exit 1 is that signature, not a broken build. Two traps: a bound written against the final combined file can never pass at an earlier chunk's stage, and the job status never echoes the test_cmd, so a failing job cannot be diagnosed from its result alone. Fix: put a whole-file count clause only in the last chunk touching the file, echo the count so the number lands in the tail, and record each chunk's exact test_cmd in the report at queue time.
