---
id: infrastructure.gotcha-granite-scale-keys
title: Granite scale keys exist; the no-scaling-multipliers claim is stale
kind: gotcha
area: infrastructure
topics: [llm, granite]
sources: ["src/engine/llm/llm_model.cpp:Llm_ModelLoad"]
paths: [src/engine/llm/llm_model.cpp, src/engine/llm/llm_forward.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 8d1bcd14 kbcards-llm-3893-b3
status: draft
---
Proposal 871 said no scaling multipliers exist in src/engine/llm; PR 4053 has since landed. Llm_ModelLoad reads optional scale knobs; defaults are exact identities: attention.scale (0, meaning 1/sqrt(headDim)), embedding_scale, residual_scale, logit_scale (1). llm_forward.cpp applies them: embedding_scale scales embeddings, residual_scale the residual add, positive attention.scale replaces 1/sqrt(headDim), logit_scale divides logits when nonzero.
