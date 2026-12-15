---
id: tools-and-ci.gotcha-scenarios-use-std-filesystem-not-windows-headers
title: Scenario code uses std::filesystem instead of direct.h/windows.h; swe_scenes.cpp uses it because MinGW mkdir takes one argument
kind: gotcha
area: tools-and-ci
topics: [scenarios, windows, build]
sources: [tests/scenarios/trader_talk_engine_synthetic.cpp, src/engine/swe_scenes.cpp, "#3893"]
paths: [tests/scenarios/trader_talk_engine_synthetic.cpp, src/engine/swe_scenes.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 81c9f940 kb-tools-cards-3893zza
status: draft
---

tests/scenarios/trader_talk_engine_synthetic.cpp includes <filesystem>; its #ifdef _WIN32 branch holds only the comment "nothing: std::filesystem replaces <direct.h>/<windows.h>, which clash with raylib's headers". Its fs::create_directories("models", ec) call carries the comment "portable (MinGW mkdir takes one argument)". In cleanup, std::filesystem::remove("models", rmEc) (the error_code overload) removes the models folder only if the scenario created it (g_modelsCreated); the fixture file models/trader_synth_engine.rbm is removed with C std::remove.

src/engine/swe_scenes.cpp includes <filesystem> and calls std::filesystem::create_directories with the comment "portable (MinGW mkdir takes one argument)"; it does not mention direct.h or windows.h.

State nothing beyond these two files and their comments: the direct.h/windows.h replacement comment belongs to trader_talk_engine_synthetic.cpp only, and do not say the scenario "removes its fixture directory" with std::filesystem.
