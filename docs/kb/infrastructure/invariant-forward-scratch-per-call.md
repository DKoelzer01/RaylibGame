---
id: infrastructure.invariant-forward-scratch-per-call
title: The forward pass keeps no mutable static state; scratch is per-call local
kind: invariant
area: infrastructure
topics: [llm, threading]
sources: ["src/engine/llm/llm_forward.cpp"]
paths: [src/engine/llm/llm_forward.cpp]
confidence: code-verified
verified: 2026-12-13 8d1bcd14 kbcards-llm-3893-b3
status: draft
---
src/engine/llm/llm_forward.cpp has no static mutable buffers: function-scope statics are internal-linkage helpers. Every scratch buffer is a per-call local, the KV cache lives in the caller-provided LlmKv, and MatVecPoolCtx (llm_pool.cpp) holds only pointers into caller memory. Row-chunk pooling is safe by construction: ParallelRows shares no mutable state between its 16-row chunks. Concurrent forward calls cannot corrupt each other; the only shared state is the read-only weights.
