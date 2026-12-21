---
id: tools-and-ci.recipe-queue-large-new-file-append-batch
title: "Queueing a new file too large for one spec: a sequential append/insert batch"
kind: recipe
area: tools-and-ci
topics: [code_worker, spec, batch, new-file]
sources: [tools/llm-bench/worker-rules.md, tools/llm-bench/worker.sh, tools/llm-bench/bin/testcmd.sh, CMakeLists.txt, "#3893"]
paths: [tools/llm-bench/worker.sh, tools/llm-bench/bin/testcmd.sh, CMakeLists.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-15 482c47f7 kb-wordcount-recipe-fix-3893
status: draft
---
code_worker refuses a spec over 6,000 characters (past jobs also start failing above the ~2,500 soft cap), so a new file whose content exceeds one spec is queued as a sequential batch: chunks run in submit order, each on top of the passed ones, and every intermediate state must compile.

Chunk 1 says create <path> and pastes a working prefix verbatim. Later chunks paste the verbatim remainder with an exact anchor in the spec - 'append to the END of <path>', or 'insert immediately BEFORE <the line closing <construct>>' - so no chunk has to guess placement.

spec_lint sees only the base branch, so every later chunk's spec must still contain the literal phrase create <basename> even though an earlier chunk creates the file: the files rule fails a file not on the base unless the spec says the job creates it, and the fail detail suggests only that phrase (tools-and-ci.gotcha-spec-lint-batch-created-file). Prefer merging chunks when the whole content fits one spec.

Intermediate chunks get a build-only test_cmd - an incremental game build plus the unit-test binary with a filter matching one existing test - which keeps the chunk KIND unit and compiles the new file; exact runnable shapes are in tools-and-ci.subsystem-code-worker-test-cmd. The command runs inside testcmd.sh's timeout 600, so it must be incremental against the warm build cache. The final chunk carries the real test_cmd (for a scenario file, the game run of that scenario).

Caveats: a half-written file may leave unused helpers (-Wunused-function), but the game targets compile with -Wall and no -Werror - only -Werror=format and -Werror=format-security (CMakeLists.txt) - and new warnings are reported, not rejected (tools/llm-bench/worker-rules.md). Verbatim-paste specs over the ~2,500 soft cap, and the build-only intermediate test_cmd's warning that it selects no new tests, are acceptable.
