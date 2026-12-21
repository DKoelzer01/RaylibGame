---
id: space.gotcha-engine-model-cache-no-reset
title: The llm.cpp EngineModel cache is process-wide; LlmEngineResetForTests resets it between tests
kind: gotcha
area: space
topics: [llm, engine-backend, testing]
sources: ["src/space/llm.cpp:LlmEngineModel", "src/space/llm.cpp:LlmEngineLoad", "src/space/llm.cpp:WriteSyntheticWeights"]
paths: [src/space/llm.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 81c9f940 kb-space-cards-3893zd
status: draft
---
src/space/llm.cpp caches the engine model in a function-local static (LlmEngineModel: loaded flag, file bytes, parsed RbmFile, tokenizer, LlmModel) and nothing unloads it; the only reset is test-only: LlmEngineResetForTests (file scope in src/space/llm.cpp just after the anonymous namespace closes, declared test-only in src/space/llm.h) takes g_engineMu, reassigns LlmEngineModel() to a fresh EngineModel and clears g_lastEngineRunUsedPool. LlmEngineLoad scans the models directory for .rbm files (scanned exactly like Llm_WeightsPresent), sorts them, takes the first, then runs Rbm_ReadFile, Rbm_Parse with verification, Tok_Load and Llm_ModelLoad; it caches only on success, and a failure is retried on the next call. Callers (grep LlmEngineResetForTests over src/ and tests/): in llm.cpp EngineLoadUsesBaseEntry, PartialStreamsFromEngineBackend, EngineRunPromptTooLongFallsBackToScripted, the four WarmUp tests (WarmUpLoadsEngineModel, WarmUpThenRequestStillCompletes, WarmUpTwiceDoesNotCrash, WarmUpNoOpWhenEngineOff), the adapter tests (EngineAdapterClassLoads, EngineBadAdapterEntryKeepsBase, EngineRunUsesAdapterClass, EngineRunUsesTradeGrammarWithAdapter, EngineAdapterBaseHashMismatchSkipped, EngineAdapterShaMismatchSkipped) and the prefix-cache and pool tests (EngineRunPrefixCacheSameReply, EnginePoolOptInRunsAndIsDeterministic, EngineRunPrefixPerAdapter, EngineRunPrefixSharedAcrossTraders, EngineWarmPrefixEntryReusedByRun, WarmPrefixHitsWithAdapter, EnginePrefixNotReusedAcrossReweights); in trader.cpp ONLY the single test TraderTalk.EngineFailureReasonSurfaced. EngineModelLoadsSyntheticRbm, EngineRunSyntheticTradeReply and EngineBackendRunsWhenFlagAndWeights never call it, so declaration order still decides which cached model those tests see.
