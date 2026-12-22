---
id: tools-and-ci.gotcha-must-fail-on-base-new-symbols
title: must_fail_on_base cannot be used when the chunk's tests call the chunk's own new symbols
kind: gotcha
area: tools-and-ci
topics: [code_worker, tests]
sources: [tools/llm-bench/worker-rules.md, tools/llm-bench/worker.sh, tools/llm-bench/bin/mustfail.sh, "#2214"]
paths: [tools/llm-bench/worker-rules.md, tools/llm-bench/worker.sh, tools/llm-bench/bin/mustfail.sh]
confidence: doc-derived
supersedes: []
verified: 2026-12-15 81c9f940 kb-tools-cards-3893zza
status: draft
---
The worker rules say to set `must_fail_on_base=true` for test-and-fix chunks. The check applies only the test part of the diff (files under tests/, plus additions inside a source file's `RAYLIBGAME_UNIT_TESTS` block) to the base and runs test_cmd. When those tests call functions the chunk itself adds (the usual new-feature case), the test command fails only to build, mustfail.sh exits 10 and the job stays `tests_pass` with the fails_on_base note "build only: the tests need code the fix adds (check they assert the behaviour)", so the flag proves nothing; `test_passes_on_base` needs exit 11 (the test passes on base) with the flag on and the chunk's own test passing, and `build_fail` is the chunk's own test run failing to build, not the base check.

Set `must_fail_on_base=false` for such chunks and say so in the chunk (docs/delegates/protocol.md rule 1; tools/llm-bench/worker-rules.md section 3). Keep it true when the test only exercises existing behaviour (a bug fix, a widened range check) or lives in its own tests/ file without the new symbols. Chunks run in submit order, each on top of the earlier passed ones, so a chunk needing an earlier chunk's symbols must be submitted after it. `spec_lint` takes the same flag (infrastructure.spec-lint).
