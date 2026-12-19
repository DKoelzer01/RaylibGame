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
Check 5 in tools/ci/static_checks.sh runs one awk pass over tests/scenarios/*.cpp that records, per file, only the first scenario registration's name and the first `s.tags = {...}` list: the awk flags gotn and gott stop each extraction after its first match. A second scenario in the same file is not tag-checked, so check 5 reports nothing for its tags, whichever of the four runner tag lists read from .github/workflows/selfhosted.yml they match. Consequence for multi-scenario files: only the first scenario's tags must satisfy the one-list-or-local-only rule (tools-and-ci.invariant-scenario-one-runner-step); the rest are not checked by CI, and to run on the runner a later scenario still needs a tag that appears in one of those lists.
