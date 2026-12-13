---
id: space.gotcha-llm-pump-engine-fallback-drops-error
title: The engine-backend fallback in Llm_Pump delivers Ok and drops the error
kind: gotcha
area: space
topics: [llm, async, testing]
sources: ["src/space/llm.cpp:Llm_Pump", "src/space/llm.cpp:LlmEngineRun"]
paths: [src/space/llm.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 75a02bd6 kbcards-llm-3893-b2
status: draft
---
When the engine backend (RAYLIBGAME_LLM_ENGINE_BACKEND, weights present) fails, the dev-done branch of Llm_Pump in src/space/llm.cpp - `if (!ok && it->engine)` - delivers LlmStatus::Ok with text = ScriptedReply(), and the error string LlmEngineRun fills in *err ("generation failed", "generation did not finish") is dropped: the pump reads done/ok/text/ms from DevState under the mutex but never error. Test and CI output cannot tell an engine failure from a scripted success - the text just reads "scripted reply N". To see the real cause, call LlmEngineRun directly (it returns the error via std::string* err); Llm_Submit / Llm_Pump never expose it.
