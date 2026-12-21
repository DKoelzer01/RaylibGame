---
id: tools-and-ci.recipe-kb-card-word-count-test-cmd
title: "Check a docs/kb card's body word count with the chunk's own shell test_cmd"
kind: recipe
area: tools-and-ci
topics: [kb, cards, code_worker, test_cmd]
sources: [docs/kb/README.md, tools/ci/static_checks.sh, tools/llm-bench/worker.sh, tools/llm-bench/bin/testcmd.sh, tools/llm-bench/bin/mini_agent.py, "#3943", "#3893"]
paths: [docs/kb/README.md, tools/ci/static_checks.sh, tools/llm-bench/worker.sh, tools/llm-bench/bin/testcmd.sh, tools/llm-bench/bin/mini_agent.py]
confidence: code-verified
supersedes: []
verified: 2026-12-15 482c47f7 kb-wordcount-recipe-fix-3893
status: draft
---
Static check 18 (tools/ci/static_checks.sh) validates a card's front matter only - closing ---, required fields, quoting of a title or id value containing colon-space - and only for cards changed against BASE; no check there counts the body's words. The per-kind ranges live in docs/kb/README.md: gotcha, invariant, deadend and switch 50-150; recipe and state 150-400; subsystem 150-600; overview 300-600.

A docs-only code_worker chunk therefore guards its own count with a plain shell test_cmd:

b=$(awk '/^---$/{c++; next} c>=2' <card path> | wc -w); echo "body words: $b"; [ "$b" -ge <min> ] && [ "$b" -le <max> ]

The awk prints every line after the closing front-matter line (the body), wc -w counts it, and the bracket test's exit status is the verdict: a test_cmd mentioning none of the unit-test binary, the game binary or --scenario is labeled KIND plain (tools/llm-bench/worker.sh; the full classification is in tools-and-ci.subsystem-code-worker-test-cmd), testcmd.sh skips the build, and the command's own exit status ends the job. The echoed count lands in the raw test log, so the status's test_output_tail - its last 25 lines - shows it. Keep the spec text free of the uppercase test-mention trigger tokens: a docs-only job gets no model-rules block, but the strict-tests gate still scans the spec text, and a match ends the job tests_missing (infrastructure.gotcha-docs-only-spec-tokens).
