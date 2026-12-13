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
`enum LlmPath : int { kLlmPathRef = 0, kLlmPathTwin = 1 }` (src/engine/llm/llm_model.h) selects which quantization path a generation call uses; it is not a thread knob. Masked generation (Llm_GenerateMasked, called e.g. from tools/llm/llmrun.cpp) is single-threaded: no thread pool in llm_forward.cpp. The one-thread-by-default requirement for LLM tooling is satisfied by design: do not add a --threads flag or a worker pool around Llm_GenerateMasked without a measured reason.
