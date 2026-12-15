---
id: ui-ux.gotcha-llm-engine-failure-becomes-scripted-ok
title: Engine failure becomes a scripted Ok; the cause reads back from Llm_LastEngineError
kind: gotcha
area: ui-ux
topics: [llm, trader]
sources: ["src/space/llm.cpp:Llm_Submit", "src/space/llm.cpp:Llm_Pump", "src/space/llm.cpp:Llm_LastEngineError", "src/space/trader.cpp:Trader_TalkBegin", "#3893"]
paths: [src/space/llm.cpp, src/space/trader.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 81c9f940 kb-uiux-cards-3893zzc
status: draft
---

In src/space/llm.cpp, Llm_Submit checks the dev backend first:
RAYLIBGAME_LLM_DEV_BACKEND non-empty runs PtLlm_Call on a detached thread
with the entry's e.engine left false. Then it checks the engine backend
(EngineBackendEnabled() and Llm_WeightsPresent()), which clears
g_lastEngineError and sets e.engine. Otherwise the entry is scripted, and
Llm_Pump delivers it on the first pump: Ok, or Timeout once the deadline
passed. A finished dev entry with !ok and e.engine is delivered as
LlmStatus::Ok with res.text = ScriptedReply(), and the error string goes to
g_lastEngineError; Llm_LastEngineError() returns "" when the engine never
failed. A failed dev-backend entry (no e.engine) is delivered Failed, or
Timeout after its deadline. In src/space/trader.cpp, Trader_TalkBegin
appends " (engine: err)" to the refusal reason when Llm_LastEngineError() is
non-empty, on both Failed paths. See ui-ux.recipe-scripted-llm-reply and
space.gotcha-llm-pump-engine-fallback-drops-error.
