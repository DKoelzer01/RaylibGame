---
id: space.gotcha-engine-model-cache-no-reset
title: The llm.cpp EngineModel cache is process-wide with no reset; test declaration order pins the fixture
kind: gotcha
area: space
topics: [llm, engine-backend, testing]
sources: ["src/space/llm.cpp:LlmEngineModel", "src/space/llm.cpp:LlmEngineLoad", "src/space/llm.cpp:WriteSyntheticWeights"]
paths: [src/space/llm.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 8d1bcd14 kbcards-llm-3893-b3
status: draft
---
src/space/llm.cpp caches the engine model in a function-local static (LlmEngineModel: loaded flag, file bytes, parsed RbmFile, tokenizer, LlmModel) and nothing unloads or resets it. LlmEngineLoad scans the models directory for .rbm files (scanned exactly like Llm_WeightsPresent), sorts them, takes the first, then runs Rbm_ReadFile, Rbm_Parse with verification, Tok_Load and Llm_ModelLoad; it caches only on success, and a failure is retried on the next call. Consequence for the unit tests: gtest runs them in declaration order, so the first engine test that loads (EngineModelLoadsSyntheticRbm, writing models/llm_engine_test.rbm via WriteSyntheticWeights) pins the cached model for the whole process. Later engine tests (EngineRunSyntheticTradeReply, EngineBackendRunsWhenFlagAndWeights, EngineBackendFallsBackToScriptedWithoutWeights, EngineBackendOffByDefault) can rewrite the .rbm but keep reusing the cache, so a fixture change is visible only to tests ordered before the first load.
