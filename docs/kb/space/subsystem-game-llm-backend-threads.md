---
id: space.subsystem-game-llm-backend-threads
title: The game LLM backend runs one generation at a time on its own detached thread, unbonded from the pool and scheduler
kind: subsystem
area: space
topics: [llm, threading, engine-backend]
sources: ["src/space/llm.cpp:Llm_Submit", "src/space/llm.cpp:LlmEngineRun", "src/engine/llm/llm_pool.h", "src/engine/jobsystem.cpp", "docs/project/design/model-runtime.md"]
paths: [src/space/llm.cpp, src/engine/llm/llm_pool.h, src/engine/jobsystem.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 8d1bcd14 kbcards-llm-3893-b3
status: draft
---
Llm_Submit (src/space/llm.cpp) spawns a detached std::thread per request in both async branches: the dev backend (PtLlm_Call with a 10 s transport timeout) and the engine backend, which runs when RAYLIBGAME_LLM_ENGINE_BACKEND is set to something other than empty or "0" and Llm_WeightsPresent() holds. Each thread's state lives in a shared_ptr DevState with its own mutex, so the request outlives the submit call. LlmEngineRun then serialises everything with a function-local static mutex: one generation at a time per process. It fails with "no messages" or "no grammar" when either is empty, encodes the last message with Tok_Encode, compiles the grammar, builds the mask trie, seeds the sampler with a fixed 0, and calls Llm_GenerateMasked on kLlmPathRef directly: single-threaded, no pool, then Tok_Decode. The engine side of src/space never touches LlmPool (the dedicated inference pool of src/engine/llm; the only creator and starter is tools/llm/llmrun.cpp, and the pool is only passed by llmrun, since #3598 added an optional LlmPool to the forward pass; model-runtime.md's #3567 section predates that) nor LlmSched (the request scheduler of #3122; its defaults live in infrastructure.invariant-llmsched-defaults). The game job system is separate again: src/engine/jobsystem.cpp defaults to one thread per core minus one, "leave a core for the main/render thread" (env switches RAYLIBGAME_JOB_THREADS and RAYLIBGAME_JOB_PRIORITY). Net effect: the game backend is unbonded from the inference pool and scheduler, and one process serves at most one concurrent generation.
