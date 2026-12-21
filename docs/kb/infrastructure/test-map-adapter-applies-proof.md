---
id: infrastructure.test-map-adapter-applies-proof
title: "Where the adapter-applies proof lives: model-level output tests vs engine-level load-flag tests"
kind: test-map
area: infrastructure
topics: [llm, adapters, tests]
sources: ["#1677", "#3104", "src/engine/llm/llm_forward.cpp:RowsWithFileLoadedAdapter", "src/space/llm.cpp:EngineAdapterClassLoads", "src/space/llm.cpp:EngineValidShaAdapterChangesLogits"]
paths: [src/engine/llm/llm_forward.cpp, src/space/llm.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-17 d1cae81e delegate lw23
status: draft
---

Output-level proof that an adapter changes computation lives at two levels.

Model level (src/engine/llm/llm_forward.cpp): TEST_F(LlmForward, RowsWithFileLoadedAdapter) loads Synth_Rba(1,2) via Llm_AdapterLoad and asserts maxDiff > 1e-6 between adapted and base forward rows fed the same tokens {259, 264, 10}. TEST_F(LlmForward, MaskedZeroBAdapterMatchesBaseOutput) asserts an adapter whose B matrices are all zero reproduces the base greedy output of Llm_GenerateMasked exactly. TEST_F(LlmForward, MaskedNonZeroAdapterChangesGreedyOutput) asserts a fixed adapter at scale 8 moves the greedy text on at least one of three prompts and repeats identically.

Engine level (src/space/llm.cpp): LlmEngineLoad verifies each manifest "adapter" line by sha256 and loads it with Llm_AdapterLoad; LlmEngineRun picks the adapter by req.adapterClass. The engine tests originally covered only flags and completion: TEST(Llm, EngineAdapterClassLoads) asserts adapters.at("trader").loaded; TEST(Llm, EngineRunUsesAdapterClass) asserts non-empty reply text only; TEST(Llm, EngineAdapterShaMismatchSkipped) asserts adapters.empty() plus a successful base run. No test compared an engine-run reply or logits with vs without a valid-sha adapter; #3104 added both directions: TEST(Llm, EngineValidShaAdapterChangesLogits) (maxDiff > 1e-6 between the engine model's logits with and without the adapter) and TEST(Llm, EngineWrongShaAdapterReplyMatchesBase) (the reply equals a base run with no adapter).
