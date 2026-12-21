---
id: infrastructure.invariant-llm-engine-mutex
title: "Engine generations serialize on g_engineMu; game-backend use of the shared pool is serialized with them"
kind: invariant
area: infrastructure
topics: [llm, threading]
sources: ["src/space/llm.cpp:LlmEngineRun", "src/space/llm.cpp:LlmEngineWarmPrefix", "src/engine/llm/llm_pool.cpp:Llm_SharedPool"]
paths: [src/space/llm.cpp, src/engine/llm/llm_pool.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 4ecf5285 kb-infra-triage-3893g
status: draft
---
src/space/llm.cpp serializes game-LLM engine operations on one process-wide mutex, g_engineMu: LlmEngineRun takes it as its first statement and holds it for the whole generation (tokenization, KV prefix build, masked generation); LlmEngineWarmPrefix locks it for its prefix build; the warm-up thread locks it around its model load; LlmEngineResetForTests locks it. LlmEngineLoad has no lock of its own, so its callers take g_engineMu first. The shared pool (src/engine/llm/llm_pool.cpp, created once under std::call_once inside Llm_SharedPool) is obtained only in LlmEngineRun and LlmEngineWarmPrefix, so the game backend's use of that pool runs while holding g_engineMu and the two engine operations do not overlap. Any new engine path must hold g_engineMu for its whole duration.
