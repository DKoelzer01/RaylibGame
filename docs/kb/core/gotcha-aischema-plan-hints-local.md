---
id: core.gotcha-aischema-plan-hints-local
title: "Ai_ValidatePlanHints is file-local to aischema.cpp: external callers score a plan-hints reply with Ai_ParsePlanText"
kind: gotcha
area: core
topics: [llm, evals, schema]
sources: [src/engine/llm/aischema.cpp:Ai_ValidatePlanHints, src/engine/llm/aivalidate_plan.h, src/engine/llm/aieval.cpp:AiEval_ScorePlanCase, "#4124"]
paths: [src/engine/llm/aischema.cpp, src/engine/llm/aivalidate_plan.cpp, src/engine/llm/aieval.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 81c9f940 kb-core-cards-3893zu
status: draft
---

Ai_ValidatePlanHints (src/engine/llm/aischema.cpp) sits in that file's anonymous namespace and is not exported: AiSchema_Validate dispatches the validator id "layout_hints_building_v1" to it, and it parses the reply through Ai_ParsePlanText. Code outside aischema.cpp that scores a plan-hints reply calls Ai_ParsePlanText (src/engine/llm/aivalidate_plan.h) directly: AiEval_ScorePlanCase in src/engine/llm/aieval.cpp sets schemaValid from its bool and reason string. Clamping is separate: Ai_ClampPlanHints, same header. The trader counterpart Ai_ValidateTradeReply is declared in aischema.h.
