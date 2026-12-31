---
id: infrastructure.gotcha-decbench-prefill-path
title: "llmrun decbench prefill timing depends on --prefill: tokens, batched or both, default tokens"
kind: gotcha
area: infrastructure
topics: [llm, cli, benches]
sources: ["tools/llm/llmrun.cpp", "src/engine/llm/llm_forward.cpp:Llm_ForwardPrefill", "#4093", "#4105"]
paths: [tools/llm/llmrun.cpp, src/engine/llm/llm_forward.cpp, src/engine/llm/llm_sched.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-21 917adc9a
status: draft
---
llmrun decbench takes an optional --prefill flag with tokens, batched or both, default tokens (tools/llm/llmrun.cpp). "tokens" times a loop of one Llm_ForwardToken per prompt token; "batched" times one Llm_ForwardPrefill call; "both" runs both and prints an extra decbench-batched line per run. #4093 measured only the per-token path; #4105 added the flag.

Llm_ForwardPrefill (src/engine/llm/llm_forward.cpp) also serves Llm_GenerateMasked, Llm_KvPrefixBuild and the llm_sched.cpp scheduler step (one call per prompt chunk), so decbench's default "tokens" mode does not time the path the engine serves. A decbench prefill number therefore describes only the mode that ran: the decbench line carries the timed path's number, and only "both" also prints decbench-batched.

decbench also always runs kLlmPathTwin (integer SIMD dots; a pool only with --threads above 1). The game by default serves kLlmPathTwin with the shared pool (RAYLIBGAME_LLM_ENGINE_POOL unset or not "0"; "0" keeps kLlmPathRef with no pool), so decbench tok/s is still not the in-game speed.
