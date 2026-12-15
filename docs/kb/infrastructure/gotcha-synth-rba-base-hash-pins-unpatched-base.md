---
id: infrastructure.gotcha-synth-rba-base-hash-pins-unpatched-base
title: Synth_Rba base_hash pins the unpatched ctx-128 base
kind: gotcha
area: infrastructure
topics: [llm, adapter, synth-fixture, engine]
sources: ["src/engine/llm/llm_adapter.cpp:Synth_Rba", "src/engine/llm/llm_adapter.cpp:Llm_AdapterLoad", "src/space/llm.cpp:WriteUnpatchedEngineBase", "src/space/llm.cpp:WriteSyntheticWeights", "#3104"]
paths: [src/engine/llm/llm_adapter.cpp, src/space/llm.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 81c9f940 kb-infra-cards-3893m
status: draft
---
Synth_Rba (llm_adapter.cpp) hashes its own unpatched Synth_Rbm base — Llm_ModelHash, FNV-1a 64 over the base file's bytes — into rba.base_hash, and Llm_AdapterLoad rejects any other hash with "adapter is for a different base model". The engine fixture WriteSyntheticWeights (space/llm.cpp) rewrites qwen3.context_length from 128 to 512 before converting, so the patched models/llm_engine_test.rbm matches no Synth_Rba hash. Adapter engine tests write their base with WriteUnpatchedEngineBase instead — Synth_Rbm(1) as-is, whose comment says an adapter is only valid against that file. EngineRunUsesTradeGrammarWithAdapter pairs it with the real trade grammar (maxTokens 94): the adapter loads, but LlmEngineRun fails with "generation did not finish" — the greedy synthetic model never emits eos inside the grammar within the ctx-128 budget. EngineAdapterBaseHashMismatchSkipped shows Synth_Rba(2) against a Synth_Rbm(1) base is skipped at load even though the manifest sha256 passes. See infrastructure.invariant-synth-context-length-pinned.
