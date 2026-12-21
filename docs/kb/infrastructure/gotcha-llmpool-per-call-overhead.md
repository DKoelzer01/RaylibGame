---
id: infrastructure.gotcha-llmpool-per-call-overhead
title: "LlmPool ParallelRows: a handshake per call; inline is threads==0 only"
kind: gotcha
area: infrastructure
topics: [llm, performance]
sources: ["src/engine/llm/llm_pool.cpp (LlmPool::ParallelRows, Llm_MatVecPool)", "#3598"]
paths: [src/engine/llm/llm_pool.cpp]
confidence: code-verified
verified: 2026-12-13 kb-core-infra-prog-cards-3893f
status: draft
---
**Fixed cost per call.** A ParallelRows call on a started pool (src/engine/llm/llm_pool.cpp) pays a mutex lock, a generation bump, notify_all, pullAndRun, waitRows, and retireJob. Short jobs spend a proportionally larger share of their time on that handshake.

**Inline is threads==0 only.** threads==1 does not run fn inline. Start clamps the requested thread count to 1..16, so threads==1 spawns no workers but still pays the pool handshake. The inline fallback happens only when threads==0, meaning the pool was not started.

**Chunking and fallback.** Llm_MatVecPool pulls rows in chunks of 16, hardcoded at its ParallelRows call sites. That call falls back to serial Llm_MatVec when the pool is null, threads==0, rows < 32, or the quant is not 8, 12, or 14.
