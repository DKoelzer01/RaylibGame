---
id: infrastructure.gotcha-no-lora-masked-generation
title: Llm_GenerateMasked takes a LoRA adapter; the DFA masked entry point does not
kind: gotcha
area: infrastructure
topics: [llm, lora, grammar]
sources: ["src/engine/llm/llm_model.h"]
paths: [src/engine/llm/llm_model.h, src/engine/llm/llm_forward.cpp]
confidence: code-verified
verified: 2026-12-13 8d1bcd14 kbcards-llm-3893-b3
status: draft
---
The adapter-aware entry points in src/engine/llm/llm_model.h include Llm_GenerateMasked, which takes an optional
const LlmAdapter pointer (default null, after the pool parameter) and an optional shared LlmKvPrefix; the game's
grammar path (src/space/llm.cpp) passes its request's adapter, so grammar-constrained generation runs adapted
whenever the request carries one. The forward-level entry points Llm_ForwardToken, Llm_ForwardSeqNoCache,
Llm_ForwardPrefill, Llm_ForwardRows and Llm_ForwardRowsRef each take a const LlmAdapter pointer too, default null.
Llm_GenerateMaskedDfa and plain Llm_Generate take no adapter parameter: the DFA masked path passes null to
Llm_ForwardToken internally (llm_forward.cpp), and llm_adapter.h offers only load, write and convert helpers, no
fold into base weights.
