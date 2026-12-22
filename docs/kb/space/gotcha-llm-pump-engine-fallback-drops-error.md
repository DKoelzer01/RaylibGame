---
id: space.gotcha-llm-pump-engine-fallback-drops-error
title: "Engine fallback reaches the trader as a rejected scripted reply; its cause reads back only from Llm_LastEngineError"
kind: gotcha
area: space
topics: [llm, async, testing]
sources: ["kb proposal #1567", "src/space/llm.cpp:Llm_Pump", "src/space/llm.cpp:ScriptedReply", "src/space/llm.cpp:Llm_Submit", "src/space/llm.cpp:Llm_LastEngineError", "src/space/trader.cpp:Trader_TalkBegin", "src/space/scenario.h:ScenarioCtx::check"]
paths: [src/space/llm.cpp, src/space/trader.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dd25b264 kb-factcheck
status: draft
---
When the engine backend fails, Llm_Pump (src/space/llm.cpp) delivers the pending request as LlmStatus::Ok with text = ScriptedReply() and stores the engine error in g_lastEngineError, read back by Llm_LastEngineError(); Llm_Submit clears that string on every engine-backend submit, so status and text alone cannot tell the failure from a success. With RAYLIBGAME_LLM_SCRIPTED_FILE unset, ScriptedReply() returns "scripted reply N" - not a trade reply - so the Trader_TalkBegin callback (src/space/trader.cpp) rejects it: trade {false, "trader refused", 0, 0}, state Failed, reason = validator reason (or "invalid reply") plus " (engine: <err>)". Engine partials streamed via onPartial before the failure stay in TraderTalk::partial while the final text is the fallback rejection: a prefix assertion over the partials holds only when the engine succeeded. ScenarioCtx::check (src/space/scenario.h) shows a compared value only through its detail argument; a bool check without one never surfaces the engine error text.
