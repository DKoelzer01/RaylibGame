---
id: tools-and-ci.gotcha-must-fail-on-base-new-symbols
title: must_fail_on_base cannot be used when the chunk's tests call the chunk's own new symbols
kind: gotcha
area: tools-and-ci
topics: [code_worker, tests]
sources: [tools/llm-bench/worker-rules.md, tools/llm-bench/worker.sh, "#2214"]
paths: [tools/llm-bench/worker-rules.md, tools/llm-bench/worker.sh]
confidence: doc-derived
supersedes: []
verified: 2026-12-10 e4322e9f kb-review
status: draft
---
The worker rules say to set `must_fail_on_base=true` for test-and-fix chunks. The check applies only the test part of the diff (files under tests/, plus additions inside a source file's `RAYLIBGAME_UNIT_TESTS` block) to the base and runs test_cmd. When those tests call functions the chunk itself adds (the usual new-feature case), the base does not compile and the job returns `build_fail` / `test_passes_on_base` instead of proving the test bites.

Set `must_fail_on_base=false` for such chunks and say why in the report; the reviewer reads the diff. Keep it true when the test only exercises existing behaviour (a bug fix, a widened range check) or lives in its own tests/ file without the new symbols. Chunks run in submit order, each on top of the earlier passed ones, so a chunk needing an earlier chunk's symbols must be submitted after it. `spec_lint` takes the same flag (infrastructure.spec-lint).
