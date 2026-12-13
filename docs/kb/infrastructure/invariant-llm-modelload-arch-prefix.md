---
id: infrastructure.invariant-llm-modelload-arch-prefix
title: Llm_ModelLoad prefixes meta keys with the architecture; tensor names are arch-free
kind: invariant
area: infrastructure
topics: [llm, rbm]
sources: ["src/engine/llm/llm_model.cpp:Llm_ModelLoad"]
paths: [src/engine/llm/llm_model.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 8d1bcd14 kbcards-llm-3893-b3
status: draft
---
Llm_ModelLoad (src/engine/llm/llm_model.cpp) reads general.architecture (default "qwen3"), looks up every meta key as that string plus a dot: block_count, embedding_length, attention.head_count required; feed_forward_length, attention.head_count_kv, context_length, attention.layer_norm_rms_epsilon and rope.freq_base optional (granite lacks feed_forward_length; derived from tensor dims). Tensor names carry no prefix: token_embd.weight, output.weight (absent ties the head to embeddings), output_norm.weight, blk.N.*. The arch picks the rope layout: llama and granite interleave, qwen2 and qwen3 neox.
