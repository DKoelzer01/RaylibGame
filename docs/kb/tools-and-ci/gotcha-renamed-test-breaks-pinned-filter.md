---
id: tools-and-ci.gotcha-renamed-test-breaks-pinned-filter
title: A renamed test breaks the gtest_filter a direct envelope pins
kind: gotcha
area: tools-and-ci
topics: [code_worker, direct, tests]
sources: [docs/delegates/protocol.md, tools/llm-bench/worker-rules.md, "src/engine/llm/llm_train.cpp:QNormBackwardMatchesFiniteDiff", "#3205", "#3893"]
paths: [docs/delegates/protocol.md, tools/llm-bench/worker-rules.md, src/engine/llm/llm_train.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-17 1534994a lw23-kb-card-1673
status: draft
---
A direct-task envelope pins its check: the ## Test line is the command that must pass (docs/delegates/protocol.md, direct row), and chunk rules select tests by name with --gtest_filter=Suite.Name (tools/llm-bench/worker-rules.md section 3). A change that renames the test leaves that filter matching nothing: the build succeeds, zero tests run, and the direct_test result then reports a failure with no test behind it (unverified: the status string was no_tests_ran). Example: QNormBackwardDiag in the LlmTrain suite was renamed to QNormBackwardMatchesFiniteDiff (#3205); src/engine/llm/llm_train.cpp now holds only the new name. What to do: when a direct chunk renames a test, keep the old name as a thin alias - move the body into a static helper and add a one-line test under the old name calling it - so the pinned filter and the new name both pass; drop the alias once the CI filter names the new test.
