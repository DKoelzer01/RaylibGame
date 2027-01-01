---
id: space.gotcha-adapter-load-not-observable
title: Scenarios see adapter load/skip only through LlmEngineAdapterStateForTests
kind: gotcha
area: space
topics: [llm, scenarios]
sources: ["kb proposal #1669", src/space/llm.cpp:LlmEngineLoad, src/space/llm.h, src/engine/llm/llm_adapter.h:Synth_Rba, src/engine/llm/llm_convert.h:Synth_Rbm, job 20261217-002354270-59ec]
paths: [src/space/llm.cpp, src/space/llm.h, tests/scenarios/trader_talk_engine_synthetic.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 74a74d98 claude-5567
status: draft
---
LlmEngineLoad's per-class adapter table (src/space/llm.cpp, struct EngineAdapter, em.adapters) and the Llm_AdapterLoad outcome live in llm.cpp's anonymous namespace. The one view of adapter state in src/space/llm.h is the test-only LlmEngineAdapterStateForTests(cls) (#5567): -1 = no engine model loaded, 0 = loaded without that class's adapter, 1 = with it. It does not say which adapter LlmEngineRun passed to Llm_GenerateMasked, or whether the reply changed. The other public pieces a test can use to set up the case include LlmEngineResetForTests and LlmWeightsBypassForTests (src/space/llm.h), Synth_Rba (src/engine/llm/llm_adapter.h) and Synth_Rbm (src/engine/llm/llm_convert.h), Llm_Sha256Hex (src/engine/llm/llm_sha256.h) and PtLlm_WriteFile (src/space/ptllm.h). The adapter phases of tests/scenarios/trader_talk_engine_synthetic.cpp check the accessor for "trader" (valid sha 1, wrong sha 0, missing file 0) and the end-to-end consequences: the talk settles; if Failed, the reason names the engine error and trade state is unchanged; if Done, no fallback. The settle checks alone do not tell load from skip (a skip does print an "[llm] adapter" line to stderr). Load-vs-skip through LlmEngineLoad (valid sha loads; wrong sha, base-hash mismatch or missing file skips) is also covered by unit tests inside src/space/llm.cpp: EngineAdapterClassLoads, EngineBadAdapterEntryKeepsBase, EngineRunUsesAdapterClass, EngineRunUsesTradeGrammarWithAdapter, EngineAdapterBaseHashMismatchSkipped, EngineAdapterShaMismatchSkipped, EngineValidShaAdapterChangesLogits and EngineWrongShaAdapterReplyMatchesBase.
