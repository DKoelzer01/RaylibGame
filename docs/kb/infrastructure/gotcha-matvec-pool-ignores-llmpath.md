---
id: infrastructure.gotcha-matvec-pool-ignores-llmpath
title: Llm_MatVecPool takes no path; twin-path guard required
kind: gotcha
area: infrastructure
topics: [llm, threading]
sources: ["src/engine/llm/llm_pool.cpp"]
paths: [src/engine/llm/llm_pool.cpp]
confidence: code-verified
verified: 2026-12-13 8d1bcd14 kbcards-llm-3893-b3
status: draft
---
Llm_MatVecPool (src/engine/llm/llm_pool.cpp) takes no LlmPath parameter. When it cannot pool (null pool, zero threads, fewer than 32 rows, unsupported quant) it falls back to the serial twin path, Llm_MatVec with kLlmPathTwin. Pooled results are bit-identical to serial only under kLlmPathTwin; the caller MatVecP in llm_forward.cpp guards with exactly that check. Never call it outside the twin-path guard: under another path it silently changes results.
