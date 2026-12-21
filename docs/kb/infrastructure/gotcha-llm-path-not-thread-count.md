---
id: infrastructure.gotcha-llm-path-not-thread-count
title: LlmPath is a quantization path, not a thread count
kind: gotcha
area: infrastructure
topics: [llm, inference]
sources: ["src/engine/llm/llm_model.h:LlmPath"]
paths: [src/engine/llm/llm_model.h, tools/llm/llmrun.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 75a02bd6 kbcards-llm-3893-b2
status: draft
---
`enum LlmPath : int { kLlmPathRef = 0, kLlmPathTwin = 1 }` (src/engine/llm/llm_model.h) selects which quantization path a generation call uses; it is not a thread knob. The forward pass is no longer single-thread-only: the MatVecP helper in src/engine/llm/llm_forward.cpp calls Llm_MatVecPool (src/engine/llm/llm_pool.cpp) only when the pool pointer is non-null and the path is kLlmPathTwin, so pooling is bit-safe under the twin path alone. Llm_Generate and Llm_GenerateMasked (src/engine/llm/llm_model.h) each take a trailing optional LlmPool* pool that defaults to nullptr, the serial one-thread path. LLM tooling exposes the pool as a thread knob: llmrun gen and decbench accept --threads (default 1) and llmrun bench takes a positional thread count; how the count starts an LlmPool is in infrastructure.gotcha-llmrun-threads-cli. The default stays one thread: pass a pool or --threads only with a measured reason.
