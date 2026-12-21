---
id: infrastructure.contract-llm-matmat-no-pool
title: "Llm_MatMat takes a pool: pooling is only effective on the twin path and pooled results are bit-identical to the serial call"
kind: contract
area: infrastructure
topics: [llm, pooling, bit-identity, performance]
sources: ["src/engine/llm/llm_model.h:Llm_MatMat", "src/engine/llm/llm_model.cpp:Llm_MatMat", "src/engine/llm/llm_forward.cpp:MatVecP", "src/engine/llm/llm_pool.cpp:MatVecEqualsSerial"]
paths: [src/engine/llm/llm_model.h, src/engine/llm/llm_model.cpp, src/engine/llm/llm_forward.cpp, src/engine/llm/llm_pool.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 81c9f940 kb-infra-cards-3893zc
status: draft
---
**Takes a pool, twin path only.** Llm_MatMat (declared in llm_model.h, defined in llm_model.cpp) takes `LlmPool* pool = nullptr` as its trailing parameter. The declaration comment says pooling is only effective when path == kLlmPathTwin, and pooled results are bit-identical to the serial call.

**Head logits and batched projections both take the pool.** In llm_forward.cpp the MatVecP helper routes to Llm_MatVecPool only when pool != nullptr and path == kLlmPathTwin, otherwise to Llm_MatVec. Llm_ForwardPrefill passes its pool to every projection (q, k, v, o, gate, up, down) as the trailing argument of each Llm_MatMat call.

**Bit-identity contract.** Bit-identity rests on the contract comment at the Llm_MatMat declaration: every output float is bit-identical to a per-token Llm_MatVec over the same rows. The twin path quantises x once per call (Llm_QuantizeQ8_0 / Llm_QuantizeQ8_K per token) then runs Llm_DotRowQFast per (row, token); the ref path dequantises one row and runs the scalar dot exactly as Llm_MatVec does (acc starts 0.0f, i ascending).

**Pinned by tests.** MatMat's per-token equality is pinned by LlmModel.MatMatBitIdenticalQ8 (llm_model.cpp); LlmPool.MatVecEqualsSerial (llm_pool.cpp) pins pooled MatVec against serial MatVec, not MatMat.

**Related.** Complements `infrastructure.gotcha-matvec-pool-ignores-llmpath`.
