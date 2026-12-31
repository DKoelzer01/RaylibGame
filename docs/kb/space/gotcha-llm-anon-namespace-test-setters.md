---
id: space.gotcha-llm-anon-namespace-test-setters
title: llm.cpp engine state is in an anonymous namespace; test-only setters must be defined after it closes
kind: gotcha
area: space
topics: [llm, engine-backend, testing]
sources: ["src/space/llm.cpp:EngineModel", "src/space/llm.cpp:LlmEngineResetForTests", "src/space/llm.cpp:LlmWeightsBypassForTests", "#1672", "#3104"]
paths: [src/space/llm.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 46de9de1 fact-check
status: draft
---
src/space/llm.cpp keeps the engine model state — struct EngineModel, the function-local LlmEngineModel(), g_engineMu, g_lastEngineRunUsedPool — inside the file's main anonymous namespace, which opens after the includes and the weights-bypass setter and closes before the public-API section. A test-only setter that touches any of it and is declared in llm.h cannot be defined next to LlmWeightsBypassForTests at the top of the file: those names are not in scope there. Its definition must come after the namespace closes, because anonymous-namespace members stay visible by name for the rest of the translation unit; the existing LlmEngineResetForTests (#3104) sits exactly there, and to be callable by game scenarios it also lives outside the RAYLIBGAME_UNIT_TESTS guard. Nothing in production calls it.
