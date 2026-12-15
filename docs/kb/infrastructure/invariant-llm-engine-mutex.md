---
id: infrastructure.invariant-llm-engine-mutex
title: "Engine generations serialize on g_engineMu; the shared pool never sees concurrent game-backend users"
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
src/space/llm.cpp serializes every game-LLM engine operation on one process-wide mutex, g_engineMu: LlmEngineRun takes it as its first statement and holds it for the whole generation (tokenization, KV prefix build, masked generation), and LlmEngineWarmPrefix locks the same mutex for its prefix build; model load and the test reset lock it too. Two generations therefore never run at once, so routing engine matvecs through the process-wide shared pool (src/engine/llm/llm_pool.cpp, created once under std::call_once inside Llm_SharedPool) is safe: the pool never sees concurrent ParallelRows users from the game LLM backend. Any new engine path must hold g_engineMu for its whole duration.
