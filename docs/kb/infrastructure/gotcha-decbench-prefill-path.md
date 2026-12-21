---
id: infrastructure.gotcha-decbench-prefill-path
title: llmrun decbench prefill timing depends on --prefill: tokens, batched or both, default tokens
kind: gotcha
area: infrastructure
topics: [llm, cli, benches]
sources: ["tools/llm/llmrun.cpp", "src/engine/llm/llm_forward.cpp:Llm_ForwardPrefill", "#4093", "#4105"]
paths: [tools/llm/llmrun.cpp, src/engine/llm/llm_forward.cpp, src/engine/llm/llm_sched.cpp]
confidence: code-verified
verified: 2026-12-13 99e07106
status: draft
---
llmrun decbench takes an optional --prefill flag with tokens, batched or both, default tokens (tools/llm/llmrun.cpp). "tokens" times a loop of one Llm_ForwardToken per prompt token; "batched" times one Llm_ForwardPrefill call; "both" runs both and prints an extra decbench-batched line per run. #4093 measured only the per-token path; #4105 added the flag.

Llm_ForwardPrefill (src/engine/llm/llm_forward.cpp) has no caller outside its own unit tests except llmrun decbench; the llm_sched.cpp scheduler step still feeds one prompt token per step through Llm_ForwardToken. A decbench prefill number therefore describes only the mode that ran: the decbench line carries the timed path's number, and only "both" also prints decbench-batched.
