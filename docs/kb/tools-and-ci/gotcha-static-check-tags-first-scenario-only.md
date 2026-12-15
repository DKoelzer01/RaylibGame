---
id: tools-and-ci.gotcha-static-check-tags-first-scenario-only
title: "Static check 5 tag-checks only the first scenario per file"
kind: gotcha
area: tools-and-ci
topics: [ci, static-checks, scenarios, tags]
sources: [tools/ci/static_checks.sh, .github/workflows/selfhosted.yml, "#3893", "#1367"]
paths: [tools/ci/static_checks.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-15 33c78f3e kb-ci-gotchas-1518
status: draft
---
Check 5 in tools/ci/static_checks.sh runs one awk pass over tests/scenarios/*.cpp that records, per file, only the first scenario registration's name and the first `s.tags = {...}` list: the awk flags gotn and gott stop each extraction after its first match. A second scenario in the same file is never tag-checked, so its tags can match none of the four runner tag lists read from .github/workflows/selfhosted.yml and carry no local-only tag without producing any error. Consequence for multi-scenario files: only the first scenario's tags must satisfy the one-list-or-local-only rule (tools-and-ci.invariant-scenario-one-runner-step); the rest are unchecked by CI, and the runtime still needs a valid lane tag if they should run on the runner.
