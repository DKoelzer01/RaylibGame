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
LlmEngineLoad's per-class adapter table (src/space/llm.cpp, struct EngineAdapter, em.adapters) and the Llm_AdapterLoad outcome live in llm.cpp's anonymous namespace. The one view from outside is the test-only LlmEngineAdapterStateForTests(cls) (src/space/llm.h, #5567): -1 = no engine model loaded, 0 = loaded without that class's adapter, 1 = with it. It does not say which adapter LlmEngineRun passed to Llm_GenerateMasked, or whether the reply changed. tests/scenarios/trader_talk_engine_synthetic.cpp checks it for "trader" after each adapter phase (valid sha 1, wrong sha 0, missing file 0); a Done-or-Failed settle check alone passes whether or not the adapter loads. Base-hash mismatch and changed logits are covered by the unit tests inside src/space/llm.cpp: EngineAdapterBaseHashMismatchSkipped, EngineValidShaAdapterChangesLogits and EngineWrongShaAdapterReplyMatchesBase.
