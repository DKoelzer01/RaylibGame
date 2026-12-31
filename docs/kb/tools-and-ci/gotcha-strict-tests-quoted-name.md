---
id: tools-and-ci.gotcha-strict-tests-quoted-name
title: "Quoting an existing SCENARIO or TEST name in a spec switches off the bare-word strict-test demand"
kind: gotcha
area: tools-and-ci
topics: [code_worker, specs, tests, scenarios]
sources: ["tools/llm-bench/bin/mini_agent.py:wants_new", "tools/llm-bench/bin/mini_agent.py:missing", "kb proposal 1918"]
paths: [tools/llm-bench/bin/mini_agent.py]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1fd2e919 kb-tools-5
status: draft
---
mini_agent.py sets `wants_new` (the diff must add at least one test line) when the spec names a test the base lacks, OR when it names no test at all and matches the bare regex `TEST|SCENARIO|\bdef test_|unittest`. A full-form name that already exists on the base, such as `SCENARIO("render/taa-jitter")` or a `TEST(Suite, Name)`, counts as naming a test: the bare-word clause is skipped, and since the name is not new nothing is demanded.

So a chunk that only changes constants, whose spec says `$TESTS` or SCENARIO in prose, ends tests_missing unless it also quotes an existing test in full form. With the quote, it passes the strict check without adding a test.

The reverse trap: a spec that relies on the bare words to force a new test loses that demand as soon as it quotes an existing test as an insertion anchor. Name the new test in full form to keep it.

The placeholder names `TEST(..., Name)` and `SCENARIO("area/name")` are ignored. More on test_cmd and strict checks: tools-and-ci.subsystem-code-worker-test-cmd.
