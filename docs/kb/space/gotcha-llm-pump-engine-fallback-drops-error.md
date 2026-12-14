---
id: space.gotcha-llm-pump-engine-fallback-drops-error
title: Llm_Pump's engine fallback delivers Ok; the cause reads back from Llm_LastEngineError
kind: gotcha
area: space
topics: [llm, async, testing]
sources: ["src/space/llm.cpp:Llm_Pump", "src/space/llm.cpp:Llm_LastEngineError", "src/space/llm.cpp:LlmEngineRun"]
paths: [src/space/llm.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 kb-llm-followup-cards-3893h
status: draft
---
When the engine backend (RAYLIBGAME_LLM_ENGINE_BACKEND + weights) fails, the dev-done branch of Llm_Pump in src/space/llm.cpp - if (!ok && it->engine) - delivers LlmStatus::Ok with text = ScriptedReply() and stores the engine error LlmEngineRun filled in *err in the file-static g_lastEngineError. Llm_LastEngineError() returns that string; only the fallback branch assigns it, so a later success does not clear it. Status and text alone cannot tell an engine failure from a scripted success: read Llm_LastEngineError(), or call LlmEngineRun directly (std::string* err). The unit test EngineFallbackDeliversScriptedAndRecordsCause pins it (expects "no grammar").
