---
id: infrastructure.gotcha-matmat-requantises-shared-activations
title: "Llm_MatMat re-quantises shared activations on every call"
kind: gotcha
area: infrastructure
topics: [llm, performance]
sources: ["src/engine/llm/llm_model.cpp (Llm_MatMat)", "src/engine/llm/llm_forward.cpp", "#3598"]
paths: [src/engine/llm/llm_model.cpp, src/engine/llm/llm_forward.cpp]
confidence: code-verified
verified: 2026-12-13 kb-core-infra-prog-cards-3893f
status: draft
---
**Fresh quantisation per call.** The twin path of Llm_MatMat (src/engine/llm/llm_model.cpp) quantises each token of its float x into a fresh block vector on every call; there is no cache between calls.

**Repeated cost on overlapping inputs.** The forward pass calls Llm_MatMat repeatedly on overlapping inputs: q, k, and v share XN (src/engine/llm/llm_forward.cpp), and gate and up share the post-attention activation. On the serial prefill path (#3598), XN is quantised up to three times per layer and the FFN input twice.

**Why it stands.** The API takes float activations (contract-llm-matmat-no-pool).
