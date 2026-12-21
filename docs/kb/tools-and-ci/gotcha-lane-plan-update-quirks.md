---
id: tools-and-ci.gotcha-lane-plan-update-quirks
title: "lane_plan_update does not reject mistyped parameters, and its section-name refusal fires on any section name in the text"
kind: gotcha
area: tools-and-ci
topics: [lane-plan, tools]
sources: ["notes/llm/2026-12-20-memory-triage.md on the claude-media share"]
paths: []
confidence: session-claim
supersedes: []
verified: 2026-12-20 ab08936d Planner
status: draft
---
`lane_plan_update` with mistyped parameter names is not rejected: it replaces the target section with the stray value and bumps the version (12-17: a section became "x"). The refusal "Mission, Long-term goals, Decisions: the Planner's sections" also fires when the edit text merely contains any section name (Now / Open threads / Next / Do not or the Planner's), e.g. "Next free 124+"; rephrase ("Free numbers start at 124+"). The returned `chars` is the WHOLE plan's size, so a drop alone is not a wipe; re-read with `lane_plan` after a batch of updates.
