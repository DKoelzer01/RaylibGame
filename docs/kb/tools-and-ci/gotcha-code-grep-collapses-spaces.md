---
id: tools-and-ci.gotcha-code-grep-collapses-spaces
title: "code_grep collapses runs of spaces in matched lines"
kind: gotcha
area: tools-and-ci
topics: [code-grep, specs]
sources: ["notes/llm/2026-12-20-memory-triage.md on the claude-media share"]
paths: []
confidence: session-claim
supersedes: []
verified: 2026-12-20 ab08936d Planner
status: draft
---
`code_grep` output collapses runs of spaces in matched lines (selfhosted.yml:84 `#   full   the nightly` shows as `# full the nightly`). A `fixed: true` grep for the spaced literal matches. Take exact spacing for a spec from a diff context (code_worker_status diff), never from code_grep output.
