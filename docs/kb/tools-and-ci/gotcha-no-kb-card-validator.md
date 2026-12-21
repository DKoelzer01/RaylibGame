---
id: tools-and-ci.gotcha-no-kb-card-validator
title: "Static check 18 validates docs/kb card front matter of changed cards only"
kind: gotcha
area: tools-and-ci
topics: [kb, cards, ci]
sources: ["tools/ci/static_checks.sh", "#3893"]
paths: ["tools/ci/static_checks.sh", "docs/kb"]
confidence: code-verified
supersedes: []
verified: 2026-12-15 66fbebe6 kb-card-corrections-3893-ab
status: draft
---
Static check 18 of tools/ci/static_checks.sh validates the front matter of docs/kb cards added or changed against its BASE argument: the closing ---, the required fields, and title or id values containing colon+space must be quoted. It scans only the .md files under docs/kb that changed against BASE, so a card left unchanged is never scanned, and nothing there counts a card's body words. The old consequence - that a docs-only chunk has no selectable card-format check - is stale: `git add -N -- docs/kb && BASH=bash tools/ci/static_checks.sh "$(git rev-parse HEAD)"` is one, needing no build. See tools-and-ci.gotcha-static-check-18-needs-base for BASE and the intent-to-add trick, and tools-and-ci.recipe-kb-card-word-count-test-cmd for the body word ranges and a word-count test_cmd.
