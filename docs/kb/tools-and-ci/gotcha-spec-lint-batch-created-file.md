---
id: tools-and-ci.gotcha-spec-lint-batch-created-file
title: "A batch chunk editing a file an earlier chunk creates cannot pass spec_lint's files rule; merge the two chunks"
kind: gotcha
area: tools-and-ci
topics: [code_worker, specs, batches]
sources: ["#1258", "tools/llm-bench/bin/testcmd.sh", "tools/llm-bench/bin/mustfail.sh", "spec_lint probe runs"]
paths: [tools/llm-bench/bin/testcmd.sh, tools/llm-bench/bin/mustfail.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-15 a4925c38 kb-erosion-card-fix-3893
status: draft
---
spec_lint's files rule fails every file not on the base branch unless the spec says the job creates it; its fail detail suggests only the literal phrase 'create <basename>'. Nothing expresses a chunk editing a file an earlier chunk of the same batch creates: the advisory 'the file was created earlier in the batch' does not downgrade the fail. Workaround: merge the creating and editing chunks into one create chunk. A create-and-test chunk may set must_fail_on_base=true: the test-only hunk on the base lacks the file, so the base check fails to build there, which mustfail.sh counts as the test failing (build only; see tools-and-ci.gotcha-must-fail-on-base-new-symbols). A chunk adding no test code can use a game_tests run whose gtest filter matches nothing as a compile check: gtest exits 0 on an empty selection, and testcmd.sh re-runs cmake first, picking up an earlier chunk's first test block.
