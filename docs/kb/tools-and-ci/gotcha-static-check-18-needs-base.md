---
id: tools-and-ci.gotcha-static-check-18-needs-base
title: "Static check 18 only runs with a BASE argument and only over git-tracked card diffs: new cards need git add -N first"
kind: gotcha
area: tools-and-ci
topics: [static-checks, code_worker, test-cmd, git]
sources: [tools/ci/static_checks.sh, tools/llm-bench/bin/mustfail.sh, tools/llm-bench/worker.sh, "#1435", "#3893"]
paths: [tools/ci/static_checks.sh, tools/llm-bench/bin/mustfail.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-15 ceaec799 kb-ci-gotchas-3893-s
status: draft
---

Static check 18 of tools/ci/static_checks.sh (the docs/kb card front matter: closing ---, required fields, quoting title and id values that hold a colon and a space) runs only when the script gets a BASE argument; without it the summary says only the NetMsg id check ran. It scans `git diff --name-only "$BASE" -- docs/kb`, so a new card git does not track is invisible to it until something marks it intent-to-add (`git add -N`, the trick tools/llm-bench/bin/mustfail.sh uses before its diff). For a docs-only chunk a test_cmd that really validates the new card is `git add -N -- docs/kb && BASH=bash tools/ci/static_checks.sh "$(git rev-parse HEAD)"`: no build needed (a command with no game or test-binary variable is KIND plain in tools/llm-bench/worker.sh). Without BASE it passes without checking the card; if the harness commits first, the diff against HEAD is empty and check 18 scans nothing.
