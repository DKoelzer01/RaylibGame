---
id: ui-ux.gotcha-llm-engine-failure-becomes-scripted-ok
title: Llm_Pump delivers the scripted reply as Ok when the engine run fails
kind: gotcha
area: ui-ux
topics: [llm, trader, engine-backend]
sources: [src/space/llm.cpp:Llm_Submit, src/space/llm.cpp:Llm_Pump, src/space/llm.cpp:Llm_LastEngineError, src/space/trader.cpp:Trader_TalkBegin, "#3893"]
paths: [src/space/llm.cpp, src/space/trader.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 81c9f940 kb-uiux-cards-3893zz
status: draft
---
**Routing.** Llm_Submit (src/space/llm.cpp) takes the engine backend only when EngineBackendEnabled() (RAYLIBGAME_LLM_ENGINE_BACKEND set, non-empty and not "0") and Llm_WeightsPresent() (at least one ".rbm" file under the cwd-relative "models" folder) both hold; otherwise the entry is scripted and Llm_Pump delivers ScriptedReply() on the first pump.

**Fallback.** A finished engine entry whose run failed (!ok, e.engine) is delivered by Llm_Pump as LlmStatus::Ok with res.text = ScriptedReply(), computed on the main thread; the engine's error string is written to g_lastEngineError (cleared at submit) and read back via Llm_LastEngineError() ("" when the engine never failed). A dev-backend entry that fails is delivered Failed.

**Consequence.** Status alone does not tell a scripted stand-in from a model answer on the engine backend: the result is Ok with the scripted text, and the cause sits in Llm_LastEngineError(). The Trader_TalkBegin callback (src/space/trader.cpp) reads Llm_LastEngineError() on both its not-Ok path and its usedFallback path, appending " (engine: <err>)" to the refusal reason.
