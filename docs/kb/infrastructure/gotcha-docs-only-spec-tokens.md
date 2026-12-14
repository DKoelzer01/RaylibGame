---
id: infrastructure.gotcha-docs-only-spec-tokens
title: A docs-only spec still ends tests_missing when its text contains the test-mention trigger tokens
kind: gotcha
area: infrastructure
topics: [code-worker, spec-writing, docs]
sources: ["tools/llm-bench/bin/mini_agent.py", "#682", "#3947"]
paths: [tools/llm-bench/bin/mini_agent.py]
confidence: code-verified
supersedes: []
verified: 2026-12-13 9d5cc0dc kb-core-infra-cards-3893c
status: draft
---
The wants-new-tests gate is not limited to code chunks. mini_agent.py's Agent sets a wants-new flag when the spec text (the worker's own rules block stripped first, #3943) matches its test-mention patterns; the gate then requires at least one added line matching the test-declaration patterns - a Markdown diff has none, so a docs-only job ends `tests_missing`. The patterns are regex literals in Agent's __init__ and in the added-line scan: the two uppercase gtest macro tokens (each followed by an open paren, one optionally with the fixture suffix) and two lowercase patterns. Names containing the uppercase tokens trigger it too - the strict-tests env default and the unit-test block macro are the two that bite; write "the unit-test block" and "the strict-tests env" instead of pasting them. Docs-only specs: name tests in prose ("the unit test Suite.Name"), never paste a macro literal, and set test_cmd to a docs check (e.g. `git diff --check`). The merged #3947 (#3943) only keeps the worker's own rules block out of docs-only jobs (worker.sh `docs_only`: every file under docs/) and out of the flag; the spec's own text still triggers the gate, so keep the trigger tokens out of it.
