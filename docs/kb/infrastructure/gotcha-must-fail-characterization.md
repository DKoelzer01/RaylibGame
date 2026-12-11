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
