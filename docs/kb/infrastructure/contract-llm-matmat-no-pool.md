---
id: infrastructure.contract-llm-matmat-no-pool
title: "Llm_MatMat takes a pool: only the Q8_0 twin path pools, and pooled results are bit-identical to the serial call"
kind: contract
area: infrastructure
topics: [llm, pooling, bit-identity, performance]
sources: ["src/engine/llm/llm_model.h:Llm_MatMat", "src/engine/llm/llm_model.cpp:Llm_MatMat", "src/engine/llm/llm_forward.cpp:MatVecP", "src/engine/llm/llm_pool.cpp:MatVecEqualsSerial"]
paths: [src/engine/llm/llm_model.h, src/engine/llm/llm_model.cpp, src/engine/llm/llm_forward.cpp, src/engine/llm/llm_pool.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 83a98d1e kb-review-coordinator-6
status: draft
---
**Takes a pool, q8 twin only.** Llm_MatMat (declared in llm_model.h, defined in llm_model.cpp) takes `LlmPool* pool = nullptr` as its trailing parameter. It splits rows over the pool only when path == kLlmPathTwin, the matrix is Q8_0 (quant 8), pool->Threads() > 0 and rowCount >= 32 rows; the Q6_K/Q4_K twin and the ref path stay serial. Pooled results are bit-identical to the serial call.

**Head logits and batched projections both take the pool.** In llm_forward.cpp the MatVecP helper routes to Llm_MatVecPool only when pool != nullptr and path == kLlmPathTwin, otherwise to Llm_MatVec. Llm_ForwardPrefill passes its pool to every projection (q, k, v, o, gate, up, down) as the trailing argument of each Llm_MatMat call.

**Bit-identity contract.** Bit-identity rests on the contract comment at the Llm_MatMat declaration: every output float is bit-identical to a per-token Llm_MatVec over the same rows. The twin path quantises x once per call (Llm_QuantizeQ8_0 / Llm_QuantizeQ8_K per token) then runs Llm_DotRowsQ8_0 per row over all tokens (Q8_0) or Llm_DotRowQFast per (row, token) (Q6_K, Q4_K); the ref path dequantises one row and runs the scalar dot exactly as Llm_MatVec does (acc starts 0.0f, i ascending).

**Pinned by tests.** LlmModel.MatMatBitIdenticalQ8 pins per-token equality and LlmModel.MatMatPooledEqualsSerial pins pooled MatMat against serial (both in llm_model.cpp); LlmModel.MatMatEqualsMatVecKFamily checks Q4_K/Q6_K only to a tolerance; LlmPool.MatVecEqualsSerial (llm_pool.cpp) pins pooled MatVec.

**Related.** Complements `infrastructure.gotcha-matvec-pool-ignores-llmpath`.
