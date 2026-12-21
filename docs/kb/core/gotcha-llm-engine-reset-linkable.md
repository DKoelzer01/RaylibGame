---
id: core.gotcha-llm-engine-reset-linkable
title: "LlmEngineResetForTests is linkable from game scenarios since PR #4580"
kind: gotcha
area: core
topics: [llm, testing, scenarios, engine-backend]
sources: ["src/space/llm.cpp:LlmEngineResetForTests", "src/space/llm.h:LlmEngineResetForTests", "tests/scenarios/trader_talk_engine_synthetic.cpp", "#4580", "#3104", "kb proposal #1675", "kb proposal #1671"]
paths: [src/space/llm.cpp, src/space/llm.h]
confidence: code-verified
supersedes: []
verified: 2026-12-17 d1cae81e lw23-kb-card-1675
status: draft
---

LlmEngineResetForTests, declared unconditionally in src/space/llm.h, clears the process-wide EngineModel cache in src/space/llm.cpp. Since PR #4580 (issue #3104) its definition sits outside the RAYLIBGAME_UNIT_TESTS guard, immediately after the file's anonymous namespace closes, so the game exe links it and scenario files can call it; tests/scenarios/trader_talk_engine_synthetic.cpp does. Before #4580 the definition was guard-only: a scenario that actually called it failed the game link with an opaque collect2 error and no undefined-symbol line. Multi-phase engine scenarios need the reset between phases because the engine-model cache is filled on the first successful LlmEngineLoad, nothing unloads it, and the cache and its mutex are file-local to llm.cpp, so no in-scenario workaround exists. Trap: an unused static helper calling the reset is dropped by the compiler, so a helpers-only diff links even when the symbol is missing.
