---
id: infrastructure.gotcha-must-fail-characterization
title: must_fail_on_base kills a job whose new test also passes on the old code
kind: gotcha
area: infrastructure
topics: [code_worker, tests]
sources: ["bin/mustfail.sh", "tools/llm-bench/worker-rules.md", "#3244"]
paths: [tools/llm-bench/worker-rules.md]
confidence: session-claim
supersedes: []
verified: 2026-12-10 e832bc73 kb-review
status: draft
---
`must_fail_on_base` applies only the job's test hunks to its base and requires them to FAIL there (otherwise the job ends
`test_passes_on_base`). When a chunk replaces a fallback that already satisfies the generic checks (a new roof kind that
used to fall back to another kind which also covers the area), a coverage-style test passes on the base and the flag kills
a correct job. Set the flag only for a chunk whose test asserts behaviour unique to the new path; for characterization or
coverage tests leave it off and let the reviewer read the diff (worker-rules section 3).

**Batch stacking (2026-12-11).** In a batch, a chunk's base is the stacked head (the previous passed chunk's commit), and `bin/mustfail.sh` takes `git diff HEAD` from THAT base, splits out the test hunks, resets and applies them there (exit 0 = the test fails on base, good; 11 passes on base; 12 no test hunks; 13 setup error). So: (a) sequential chunks editing the same file are must_fail-safe, each anchoring its tests after the previous chunk's, because the hunks apply to the chunk's own base; (b) a test-only guard chunk or scenario chunk stacked AFTER the fix chunk passes on its base and is left out as `test_passes_on_base`, and queued BEFORE the fix it fails only by construction. The flag is for a chunk that carries its own fix: for a fix plus a test chunk split by file, leave it unset on both, queue the fix first, and say in the report that the test fails on base by construction.
