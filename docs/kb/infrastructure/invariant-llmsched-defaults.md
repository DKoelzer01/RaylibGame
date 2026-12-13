---
id: infrastructure.invariant-llmsched-defaults
title: LlmSchedOptions defaults are the merged values, not the #3122 spec's GUESS numbers
kind: invariant
area: infrastructure
topics: [llm, scheduler]
sources: [src/engine/llm/llm_sched.h:LlmSchedOptions, "#3122"]
paths: [src/engine/llm/llm_sched.h, src/engine/llm/llm_sched.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 ddcb6fa9 kb-review-6
status: draft
---
`LlmSchedOptions` (`src/engine/llm/llm_sched.h`): `promptChunk` 64, `maxActive` 4, `heartbeatSec` 10.0, `kvBudgetBytes` 512 MiB.
The #3122 spec marked its numbers GUESS (prefill chunk 16, stall 10 s, KV 384 MB); the merged values in the header stand and
must not be "corrected" to the guesses. `LlmSchedRequest.priority` is "0 dialogue, 1 orders, 2 decisions, 3 lore"; the wider
class table (speech, dialogue, prewarm, orders, decisions, scenes, lore) is in the ai-integration-plan, not in engine code.
