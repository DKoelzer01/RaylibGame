---
id: space.gotcha-llm-engine-run-validates-before-load
title: "LlmEngineRun validates the request before LlmEngineLoad: load-path tests need a grammar"
kind: gotcha
area: space
topics: [llm, engine-backend, testing]
sources: ["src/space/llm.cpp:LlmEngineRun", "src/space/llm.cpp:LlmEngineLoad", "src/space/llm.h:LlmEngineResetForTests"]
paths: [src/space/llm.cpp, src/space/llm.h]
confidence: code-verified
supersedes: []
verified: 2026-12-15 81c9f940 kb-space-cards-3893zi
status: draft
---
LlmEngineRun rejects req.messages.empty() ("no messages") and req.grammar.empty() ("no grammar") before calling LlmEngineLoad, so a grammar-less request never reaches the engine load path. A test exercising the load path must pass a non-empty grammar - AiGrammar_TradeText over a trade AiJson ctx, as the unit test EngineBackendRunsWhenFlagAndWeights does - or the run fails with "no grammar" and the test asserts the wrong cause. Through Llm_Submit / Llm_Pump it falls back to the scripted reply; Llm_LastEngineError() reads "no grammar" (space.gotcha-llm-pump-engine-fallback-drops-error). The engine-model cache is process-wide but tests can reset it: LlmEngineResetForTests (src/space/llm.cpp, declared test-only in src/space/llm.h) takes g_engineMu, reassigns LlmEngineModel() to a fresh EngineModel and clears g_lastEngineRunUsedPool; a load-failure test that needs a fresh engine state calls it instead of relying on declaration order (see space.gotcha-engine-model-cache-no-reset for the cache details).
