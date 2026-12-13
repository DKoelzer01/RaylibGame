---
id: infrastructure.subsystem-rbmconvert-llmrun-path-proven
title: The offline GGUF to rbmconvert to llmrun path is proven end to end
kind: subsystem
area: infrastructure
topics: [llm, rbm, tooling]
sources: ["tools/llm/rbmconvert.cpp", "docs/project/design/model-runtime.md"]
paths: [tools/llm/rbmconvert.cpp, tools/llm/llmrun.cpp, docs/project/design/model-runtime.md]
confidence: code-verified
supersedes: []
verified: 2026-12-13 8d1bcd14 kbcards-llm-3893-b3
status: draft
---
The proven offline path: convert a real llama.cpp-quantised GGUF with rbmconvert (tools/llm/rbmconvert.cpp), then run the .rbm with llmrun (gen, decbench, bench, tokenize). Weights load exclusively from the .rbm (see infrastructure.gotcha-llmrun-gguf-tokenizer-only for the .gguf input llmrun does accept). Measurements live in docs/project/design/model-runtime.md: the llama.cpp baseline comparison and the #3567 decbench section, which notes the forward pass has no thread pool (only llmrun bench uses one).

Synthetic weights without a real GGUF: rbmconvert --synthetic [--seed N] out.rbm [--gguf out.gguf] (Synth_Rbm: Synth_Gguf then Rbm_ConvertGguf, declared in src/engine/llm/llm_convert.h) and rbmconvert --synthetic-lora <rank> [--seed N] out.rba (Synth_Rba, src/engine/llm/llm_adapter.cpp). No GitHub workflow or tools/ci script invokes the rbmconvert binary: CI's synthetic model comes from in-process fixtures in the unit-test block of src/space/llm.cpp: WriteSyntheticWeights creates "models", byte-patches the synthetic GGUF's qwen3.context_length kv up to kFixtureContextLength before Rbm_ConvertGguf and writes models/llm_engine_test.rbm; RemoveSyntheticWeights then removes the file and the folder (the trade-reply engine test skips the patch and writes Synth_Rbm(1) unpatched). Why the patch and the cache consequence: infrastructure.invariant-synth-context-length-pinned and space.gotcha-engine-model-cache-no-reset.
