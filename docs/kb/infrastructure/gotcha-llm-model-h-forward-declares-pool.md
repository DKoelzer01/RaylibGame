---
id: infrastructure.gotcha-llm-model-h-forward-declares-pool
title: llm_model.h forward-declares LlmPool; reverse include is circular
kind: gotcha
area: infrastructure
topics: [llm, headers]
sources: ["src/engine/llm/llm_model.h"]
paths: [src/engine/llm/llm_model.h, src/engine/llm/llm_pool.h]
confidence: code-verified
verified: 2026-12-13 8d1bcd14 kbcards-llm-3893-b3
status: draft
---
llm_pool.h includes llm/llm_model.h, so llm_model.h cannot include it back: circular. Instead llm_model.h forward-declares class LlmPool and uses it only as a pointer parameter (pool arguments of the forward and generate calls). A file needing the full type includes llm/llm_pool.h itself, as llm_forward.cpp does. Adding that include to llm_model.h breaks the build.
