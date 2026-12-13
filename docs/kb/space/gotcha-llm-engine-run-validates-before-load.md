---
id: space.gotcha-llm-engine-run-validates-before-load
title: LlmEngineRun validates the request before LlmEngineLoad: load-path tests need a grammar
kind: gotcha
area: space
topics: [llm, engine-backend, testing]
sources: ["src/space/llm.cpp:LlmEngineRun", "src/space/llm.cpp:LlmEngineLoad"]
paths: [src/space/llm.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 kb-llm-followup-cards-3893h
status: draft
---
LlmEngineRun rejects req.messages.empty() ("no messages") and req.grammar.empty() ("no grammar") before calling LlmEngineLoad, so a grammar-less request never reaches the engine load path. A test exercising the load path must pass a non-empty grammar - AiGrammar_TradeText over a trade AiJson ctx, as the unit test EngineBackendRunsWhenFlagAndWeights does - or the run fails with "no grammar" and the test asserts the wrong cause. Through Llm_Submit / Llm_Pump it falls back to the scripted reply; Llm_LastEngineError() reads "no grammar" (space.gotcha-llm-pump-engine-fallback-drops-error). A load-failure test must run before the first successful engine load: the EngineModel cache has no reset (space.gotcha-engine-model-cache-no-reset).
