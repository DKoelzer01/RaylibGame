---
id: tools-and-ci.recipe-check-base-before-speccing
title: "Check the base for a merged fix before speccing a delegate build task"
kind: recipe
area: tools-and-ci
topics: [delegates, specs]
sources: ["notes/llm/2026-12-20-memory-triage.md on the claude-media share"]
paths: []
confidence: session-claim
supersedes: []
verified: 2026-12-20 ab08936d Planner
status: draft
---
Before speccing a delegate build task, `code_body` the issue's main function, grep the base for the issue number in comments and `kb_search` the number: the fix may already be merged (12-13, #3652: every job would return `no_change`). If it is on the base, report `blocked` as a duplicate with file:line evidence instead of queueing.
