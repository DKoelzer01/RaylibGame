---
id: infrastructure.contract-llm-matmat-no-pool
title: "Llm_MatMat takes no pool: batched layer matmuls run serially while head logits keep the pool"
kind: contract
area: infrastructure
topics: [llm, pooling, bit-identity, performance]
sources: ["src/engine/llm/llm_model.h:Llm_MatMat", "src/engine/llm/llm_model.cpp:Llm_MatMat", "src/engine/llm/llm_forward.cpp:MatVecP", "src/engine/llm/llm_pool.cpp:MatVecEqualsSerial"]
paths: [src/engine/llm/llm_model.h, src/engine/llm/llm_model.cpp, src/engine/llm/llm_forward.cpp, src/engine/llm/llm_pool.cpp]
confidence: code-verified
verified: 2026-12-13 kb-light-water-core-cards-3893e
status: draft
---
**No pool parameter.** Llm_MatMat (declared in llm_model.h, defined in llm_model.cpp) has no pool parameter: it always runs serially.

**Head logits keep the pool, batched projections lose it.** In llm_forward.cpp the MatVecP helper routes to Llm_MatVecPool only when pool != nullptr and path == kLlmPathTwin, otherwise to Llm_MatVec; the head-logits matmul goes through MatVecP and keeps the pool, while the layer projections batched through Llm_MatMat lose that pool parallelism for that matmul.

**Bit-identity contract.** Bit-identity rests on the contract comment at the Llm_MatMat declaration: every output float is bit-identical to a per-token Llm_MatVec over the same rows. The twin path quantises x once per call (Llm_QuantizeQ8_0 / Llm_QuantizeQ8_K per token) then runs Llm_DotRowQFast per (row, token); the ref path dequantises one row and runs the scalar dot exactly as Llm_MatVec does (acc starts 0.0f, i ascending).

**Pinned by tests.** Pinned by the unit tests LlmModel.MatMatBitIdenticalQ8 (llm_model.cpp) and LlmPool.MatVecEqualsSerial (llm_pool.cpp); pooled results must stay bit-identical to the serial call (llm_model.h comments on Llm_ForwardToken / Llm_ForwardPrefill).

**Related.** Complements `infrastructure.gotcha-matvec-pool-ignores-llmpath`.
