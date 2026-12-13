---
id: infrastructure.gotcha-no-lora-masked-generation
title: No engine API combines a LoRA adapter with grammar-masked generation
kind: gotcha
area: infrastructure
topics: [llm, lora, grammar]
sources: ["src/engine/llm/llm_model.h"]
paths: [src/engine/llm/llm_model.h, src/engine/llm/llm_forward.cpp]
confidence: code-verified
verified: 2026-12-13 8d1bcd14 kbcards-llm-3893-b3
status: draft
---
The adapter-aware entry points in src/engine/llm/llm_model.h are all forward-level: Llm_ForwardToken, Llm_ForwardSeqNoCache, Llm_ForwardPrefill, Llm_ForwardRows and Llm_ForwardRowsRef each take a const LlmAdapter pointer, default null. Llm_GenerateMasked, Llm_GenerateMaskedDfa and plain Llm_Generate take no adapter parameter; the masked helpers pass null internally (llm_forward.cpp). So a grammar-constrained run (src/space/llm.cpp calls Llm_GenerateMasked) is always unadapted. Nor is there a merge workaround: llm_adapter.h offers only load, write and convert helpers, no fold into base weights. Combining the two means driving the forward calls by hand.
