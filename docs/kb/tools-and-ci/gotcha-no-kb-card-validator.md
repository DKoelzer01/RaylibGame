---
id: tools-and-ci.gotcha-no-kb-card-validator
title: No automated validator exists for docs/kb cards; format is convention plus review
kind: gotcha
area: tools-and-ci
topics: [kb, cards, ci]
sources: ["tools/ci/static_checks.sh", "tools/llm-bench/embedder_eval.py"]
paths: ["tools/ci/static_checks.sh", "docs/kb"]
confidence: code-verified
verified: 2026-12-13 8d1bcd14 Tools and CI
status: draft
---
No lint or validator for docs/kb cards exists in the repo: tools/ci/static_checks.sh runs no docs/kb checks, and the
only frontmatter parser under tools/ is tools/llm-bench/embedder_eval.py (_FRONTMATTER_RE), which skips a card whose
frontmatter is unusable instead of failing it. A malformed card (bad id, missing fields, wrong area folder) is caught
only by the reviewer reading the diff.

Consequence: a card-writing session copies an existing card's frontmatter exactly (id <area>.<kind>-<slug>, file
docs/kb/<area>/<kind>-<slug>.md, verified: <date> <short hash> <Area name>), and a code_worker test_cmd for a
docs-only chunk can only check file existence and the leading '---' - there is no card-format test to select.
