---
id: space.gotcha-engine-model-cache-no-reset
title: The llm.cpp EngineModel cache is process-wide; LlmEngineResetForTests resets it between tests
kind: gotcha
area: space
topics: [llm, engine-backend, testing]
sources: ["src/space/llm.cpp:LlmEngineModel", "src/space/llm.cpp:LlmEngineLoad", "src/space/llm.cpp:WriteSyntheticWeights"]
paths: [src/space/llm.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dd25b264 coordinator-15 kbpilot
status: draft
---
src/space/llm.cpp caches the engine model in a function-local static (`LlmEngineModel`: loaded flag, weights bytes and hash, parsed file, tokenizer, model, adapters, KV prefix cache) and production code never unloads it. The only reset is the test-only `LlmEngineResetForTests` (src/space/llm.cpp, declared in llm.h): under `g_engineMu` it assigns a fresh `EngineModel` and clears `g_lastEngineRunUsedPool`.

`LlmEngineLoad` loads the file named by the `base` line of `models/manifest.txt` (after verifying the pack); only without such a line does it take the first sorted `models/*.rbm`. It caches only on success; a failure is retried on the next call.

**Trap:** a test that does not reset may run on the model an earlier test loaded, so declaration order decides what it sees. `Llm.EngineModelLoadsSyntheticRbm`, `Llm.EngineRunSyntheticTradeReply` and `Llm.EngineBackendRunsWhenFlagAndWeights` never reset. A new engine test calls `LlmEngineResetForTests` after writing its weights and again at the end (grep it for the current callers, in src/ and tests/scenarios/).
