---
id: space.subsystem-game-llm-backend-threads
title: The game LLM backend runs one generation at a time; the shared pool is opt-in and the KV prefix cache defaults on
kind: subsystem
area: space
topics: [llm, threading, engine-backend]
sources: ["src/space/llm.cpp:LlmEngineRun", "src/space/llm.cpp:LlmEngineWarmPrefix", "src/engine/llm/llm_model.h", "#1666"]
paths: [src/space/llm.cpp, src/engine/llm/llm_pool.h, src/engine/jobsystem.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-17 d1cae81e lw23-kb-card-1666
status: draft
---
Llm_Submit (src/space/llm.cpp) spawns a detached std::thread per request in both async branches: the dev backend (PtLlm_Call, 10 s transport timeout) and the engine backend, which runs when RAYLIBGAME_LLM_ENGINE_BACKEND is non-empty and not "0" and Llm_WeightsPresent() holds. Each thread's state lives in a shared_ptr DevState with its own mutex. LlmEngineRun serialises everything with the process-wide static mutex g_engineMu: one generation at a time per process; it fails on empty messages or grammar.

LlmEngineRun tokenises persona plus all messages with Tok_ChatML (EngineChatMessages). The KV prefix cache is on unless RAYLIBGAME_LLM_PREFIX=0 (EnginePrefixEnabled): the request's sharedPrefix, else the whole persona, is split off as a prefix; an LlmKvPrefix keyed by EnginePrefixKey (model id, base weightsHash, adapter base hash and rank, prefix tokens) is reused or built once via Llm_KvPrefixBuild; held in an LlmPrefixCache (LRU, 128 MB default byte cap), prefixes over 1024 tokens used but never cached. The shared pool is opt-in: RAYLIBGAME_LLM_ENGINE_POOL=1 (EnginePoolEnabled) passes Llm_SharedPool() with kLlmPathTwin, otherwise nullptr with kLlmPathRef. With a caller sink an onToken callback streams Tok_Decode of the tokens so far; the request's cancel flag goes to Llm_GenerateMasked (src/engine/llm/llm_model.h). Llm_WarmUp loads the engine at start, then pre-builds the trader prefix KV entry via LlmEngineWarmPrefix(Trader_SharedPrefixText(), "trader").

The engine side of src/space never touches LlmSched (defaults in infrastructure.invariant-llmsched-defaults); the game job system (src/engine/jobsystem.cpp) is separate. Net effect: one process serves at most one concurrent generation.
