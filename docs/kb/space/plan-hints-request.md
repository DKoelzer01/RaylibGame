---
id: space.plan-hints-request
title: "Plan hints: request and clamp exist, nothing consumes them"
kind: subsystem
area: space
topics: [llm, building]
sources: ["src/space/planhints.cpp:Plan_HintsStart", "src/engine/llm/aivalidate_plan.cpp:Ai_ClampPlanHints", "src/engine/llm/aigrammar.cpp:AiGrammar_PlanHintsText", "#4124"]
paths: [src/space/planhints.cpp, src/space/planhints.h, src/engine/llm/aivalidate_plan.cpp, src/engine/llm/aivalidate_plan.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kb-factcheck
status: draft
---
`Plan_HintsStart` / `Plan_HintsPoll` / `Plan_HintsCancel` (src/space/planhints.cpp, blocking form `Plan_RequestHintsBlocking` for eval/tests) is behind `RAYLIBGAME_PLAN_LLM` (default off) and has no
caller outside its own tests; `Plan_ApplyHintsToBrief` (maps hints onto `SiteBrief`) is called only by tests too. The reply is parsed by `Ai_ParsePlanText` and clamped by `Ai_ClampPlanHints`: strings outside
`PlanCtx`'s vocabularies are dropped, storeys 1..maxStoreys, wear10 -1..9, budget 0..sizeBudget, facts only for ctx slots,
cut to 60 characters. Unset: empty string, storeys 0, wear10 -1, budget 0. The grammar is
`layout_hints_building_v1` (`AiGrammar_PlanHintsText`).
