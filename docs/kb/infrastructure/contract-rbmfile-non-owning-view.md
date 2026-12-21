---
id: infrastructure.contract-rbmfile-non-owning-view
title: RbmFile is a parsed view that does not own its bytes
kind: contract
area: infrastructure
topics: [llm, rbm, memory]
sources: ["src/engine/llm/llm_format.h:RbmFile"]
paths: [src/engine/llm/llm_format.h, src/engine/llm/llm_adapter.h]
confidence: code-verified
verified: 2026-12-13 8d1bcd14 kbcards-llm-3893-b3
status: draft
---
struct RbmFile (src/engine/llm/llm_format.h) carries a comment that buf is NOT owned and must outlive it: Rbm_Parse copies the meta into RbmMeta values and records each tensor as an offset from dataOffset; tensor bytes are reached through Rbm_TensorData (f.buf + f.dataOffset + t.offset), so buf must stay alive for every such read. Rbm_ReadFile is the owning helper: a caller-owned byte vector capped at kRbmMaxFileBytes. The adapter layer states the same rule (Llm_AdapterLoad: views alias f.buf, llm_adapter.h). src/space/llm.cpp shows the pattern: EngineModel holds the bytes and the parsed model together. Freeing, reallocating or moving the buffer under a live RbmFile, LlmModel or LlmAdapter is use-after-free.
