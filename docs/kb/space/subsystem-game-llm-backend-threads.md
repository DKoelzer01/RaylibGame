---
id: space.subsystem-game-llm-backend-threads
title: The game LLM backend runs one generation at a time; the shared pool defaults on and the KV prefix cache defaults on
kind: subsystem
area: space
topics: [llm, threading, engine-backend]
sources: ["src/space/llm.cpp:LlmEngineRun", "src/space/llm.cpp:LlmEngineWarmPrefix", "src/space/llm.cpp:EnginePoolEnabled", "src/space/llm.cpp:Llm_WarmUp", "src/space/main.cpp:Llm_WarmUp", "src/engine/llm/llm_model.h", "#1666", "kb proposal 2191", "kb proposal 2186"]
paths: [src/space/llm.cpp, src/engine/llm/llm_pool.h, src/engine/jobsystem.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-28 701cb44bc coordinator-24
status: draft
---
Llm_Submit (src/space/llm.cpp) spawns a detached std::thread per request in both async branches: the dev backend (PtLlm_Call, 10 s transport timeout) and the engine backend, which runs when RAYLIBGAME_LLM_ENGINE_BACKEND is non-empty and not "0" and Llm_WeightsPresent() holds. Each thread's state lives in a shared_ptr DevState with its own mutex. LlmEngineRun serialises everything with the process-wide static mutex g_engineMu: one generation at a time per process; it fails on empty messages or grammar.

LlmEngineRun tokenises persona plus all messages with Tok_ChatML (EngineChatMessages). The KV prefix cache is on unless RAYLIBGAME_LLM_PREFIX=0 (EnginePrefixEnabled): the request's sharedPrefix, else the whole persona, is split off as a prefix (not under 16 tokens); an LlmKvPrefix keyed by EnginePrefixKey (model id, base weightsHash, adapter identity and scale, prefix tokens) is reused or built once via Llm_KvPrefixBuild; held in an LlmPrefixCache (LRU, 128 MB default byte cap), prefixes over 1024 tokens used but never cached. The shared pool is on by default: EnginePoolEnabled reads RAYLIBGAME_LLM_ENGINE_POOL once per process and is false only when it is "0", passing Llm_SharedPool() with kLlmPathTwin; only a nullptr pool falls back to kLlmPathRef. With a caller sink an onToken callback streams Tok_Decode of the tokens so far; the request's cancel flag goes to Llm_GenerateMasked (src/engine/llm/llm_model.h). Llm_WarmUp loads the engine at start, then pre-builds the trader prefix KV entry via LlmEngineWarmPrefix(Trader_WarmPrefixText(), "trader", Trader_WarmPrefixText(true)): the shared prefix text with its newline, the same bytes as a request's sharedPrefix, plus the adapter variant. Warm-up is gated on Trader_LlmEnabled, the engine backend and weights being present, runs single-flight on a low-priority detached thread, and logs one "[llm] warm-up done" line; while it runs, Llm_Submit delivers the scripted reply at once instead of blocking on the engine mutex.

Keeping a conversation's KV between turns is off unless RAYLIBGAME_LLM_CONV_KV=1 (space.switch-llm-conv-kv).

LlmRequest.sharedPrefix is used only when non-empty and a byte-exact leading substring of persona; any other value silently splits on the whole persona, so a wrong one costs cache hits, not correctness. In a test, unsetting `RAYLIBGAME_LLM_PREFIX` leaves the cache ON; only `SetEnv(..., "0")` takes the off path (the "Switch off" phase of `EngineRunPrefixCacheSameReply` still unsets it, so it re-checks the cache hit).

No unconditional per-frame Llm_Pump exists. Each consumer pumps itself: the plan-hints request block in its own loop; Trader_TalkPump pumps only while its talk is busy (driven each frame by TraderPanel_Update). A new async consumer must call Llm_Pump from its own per-frame step and enforce its deadline, or its request may never complete.

The engine side of src/space never touches LlmSched (defaults in infrastructure.invariant-llmsched-defaults); the game job system (src/engine/jobsystem.cpp) is separate. Net effect: one process runs at most one engine generation at a time (dev-backend HTTP requests are not serialised).
