---
id: infrastructure.invariant-synth-context-length-pinned
title: Synth GGUF context_length is pinned by the LlmModel and LlmForward tests
kind: invariant
area: infrastructure
topics: [llm, fixtures, tests]
sources: ["src/engine/llm/llm_synth.cpp:Synth_Gguf", "src/engine/llm/llm_convert.cpp:Rbm_ConvertGguf"]
paths: [src/engine/llm/llm_synth.cpp, src/engine/llm/llm_convert.cpp, src/engine/llm/llm_convert.h, src/engine/llm/llm_model.cpp, src/engine/llm/llm_forward.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 75a02bd6 kbcards-llm-3893-b2
status: draft
---
Synth_Gguf (src/engine/llm/llm_synth.cpp) writes qwen3.context_length as a u32 GGUF kv; Synth_Rbm is Synth_Gguf then Rbm_ConvertGguf, both declared in llm/llm_convert.h (no llm_synth.h). Two tests pin the value: LlmModel.LoadSynth expects model.ctx to equal the synth value, and LlmForward.PrefillRejectsBadInput feeds a prompt one token past that ctx and expects rejection - raising it in llm_synth.cpp breaks both. A fixture needing a larger context must not edit Synth_Gguf: copy the bytes, patch the u32 after the "qwen3.context_length" key (GGUF kv layout: u64 key-len, key, u32 type 4, u32 value) and run Rbm_ConvertGguf on the copy (the converter passes scalar kv values through generically: types 0/2/4/7/10 become u64 meta). Weights are seed-derived, so patching metadata only keeps generation deterministic.
