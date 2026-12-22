---
id: space.gotcha-adapter-load-not-observable
title: Adapter load/skip is not observable outside llm.cpp unit tests
kind: gotcha
area: space
topics: [llm, scenarios]
sources: ["kb proposal #1669", src/space/llm.cpp:LlmEngineLoad, src/space/llm.h, src/engine/llm/llm_adapter.h:Synth_Rba, src/engine/llm/llm_convert.h:Synth_Rbm, job 20261217-002354270-59ec]
paths: [src/space/llm.cpp, src/space/llm.h, tests/scenarios/trader_talk_engine_synthetic.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-17 d1cae81e lw23-kb-card-1669
status: draft
---
LlmEngineLoad's per-class adapter table (src/space/llm.cpp, struct EngineAdapter, em.adapters) and the Llm_AdapterLoad outcome live in llm.cpp's anonymous namespace. Nothing in src/space/llm.h exposes adapter state: no public getter says whether an adapter loaded or which adapter LlmEngineRun passed to Llm_GenerateMasked. The public pieces a test can use are only LlmEngineResetForTests and LlmWeightsBypassForTests (src/space/llm.h), Synth_Rba (src/engine/llm/llm_adapter.h) and Synth_Rbm (src/engine/llm/llm_convert.h), Llm_Sha256Hex (src/engine/llm/llm_sha256.h) and PtLlm_WriteFile (src/space/ptllm.h). Scenario tests in tests/scenarios/ can therefore only assert end-to-end consequences: engine load survives a manifest "adapter" line, the talk runs through LlmEngineRun and settles, and fallback integrity holds. Load-vs-skip discrimination (valid sha loads; wrong sha, base-hash mismatch or missing file skips) is covered only by the unit tests inside src/space/llm.cpp: EngineAdapterClassLoads, EngineBadAdapterEntryKeepsBase, EngineRunUsesAdapterClass, EngineRunUsesTradeGrammarWithAdapter, EngineAdapterBaseHashMismatchSkipped, EngineAdapterShaMismatchSkipped, EngineValidShaAdapterChangesLogits and EngineWrongShaAdapterReplyMatchesBase. A direct scenario assertion would need a new test-only accessor in llm.cpp (a production change).
