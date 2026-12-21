---
id: infrastructure.filemap-llm-prefill-entry-points
title: Where prompt tokens enter the in-engine LLM: the forward entry points and their callers
kind: filemap
area: infrastructure
topics: [llm, prefill, kv-cache]
sources: ["src/engine/llm/llm_forward.cpp:Llm_ForwardPrefill", "src/engine/llm/llm_model.h", "src/engine/llm/llm_sched.cpp", "#3598"]
paths: [src/engine/llm/llm_forward.cpp, src/engine/llm/llm_model.h, src/engine/llm/llm_sched.cpp, tools/llm/llmrun.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 99e07106
status: draft
---
The forward entry points are declared in src/engine/llm/llm_model.h and defined in src/engine/llm/llm_forward.cpp. Llm_ForwardToken: one token, writes the K/V cache, RoPE at the cache position. Llm_ForwardPrefill (#3598): batched prefill of a whole prompt as rows of ONE sequence, writes the cache, bit-identical to the token-by-token Llm_ForwardToken loop; false on bad args, a position that does not fit, or cancel - cache untouched, kv->len unchanged; guarded by the LlmForward.PrefillEqualsTokenByToken test. Llm_ForwardSeqNoCache: a whole sequence as rows, no cache writes, no prefix support. Llm_ForwardRows / Llm_ForwardRowsRef: one token per row across sequences (batched decode). Callers: the llm_sched.cpp scheduler step still feeds one prompt token per step through Llm_ForwardToken ; llmrun decbench times its prefill per its --prefill flag (tokens, batched or both, default tokens, since #4105), so Llm_ForwardPrefill's callers outside its unit tests are decbench's batched and both modes (infrastructure.gotcha-decbench-prefill-path).
