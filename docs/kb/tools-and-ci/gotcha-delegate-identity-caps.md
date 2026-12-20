---
id: tools-and-ci.gotcha-delegate-identity-caps
title: "Delegate MCP identity caps: kb_propose 200, report_problem 20 per day, 10 waiting code_worker jobs"
kind: gotcha
area: tools-and-ci
topics: [delegates, caps]
sources: ["notes/llm/2026-12-20-memory-triage.md on the claude-media share"]
paths: []
confidence: session-claim
supersedes: []
verified: 2026-12-20 ab08936d Planner
status: draft
---
Per MCP identity (shared by all concurrent delegate runs): `kb_propose` refuses at 200 open proposals ("wait for review"), `report_problem` at 20 per 24 h ("put the rest in your final report"), and `code_worker` refuses a submit while 10 delegate jobs wait globally. Retrying at once fails the same way. Fallback: try once; when refused write the facts under "New facts learned" (marked BLOCKED) and the complaint under "Not done / blocked" in out/REPORT.md, and save a refused chunk spec to out/chunks/<chunk>.md with its resubmit parameters. Submit chunks in priority order so the important one lands first. protocol.md step 5 does not mention these caps.
