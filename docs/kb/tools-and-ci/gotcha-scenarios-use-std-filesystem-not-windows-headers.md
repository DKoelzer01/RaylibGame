---
id: tools-and-ci.gotcha-scenarios-use-std-filesystem-not-windows-headers
title: The trader synthetic scenario uses std::filesystem, not direct.h or windows.h
kind: gotcha
area: tools-and-ci
topics: [scenarios, windows, portability, filesystem]
sources: ["tests/scenarios/trader_talk_engine_synthetic.cpp", "src/engine/swe_scenes.cpp", "#3893"]
paths: [tests/scenarios/trader_talk_engine_synthetic.cpp, src/engine/swe_scenes.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 81c9f940 kb-tools-cards-3893zzd
status: draft
---
**Facts:** tests/scenarios/trader_talk_engine_synthetic.cpp includes <filesystem> and no <direct.h> or <windows.h>: its `#ifdef _WIN32` branch holds only a comment saying std::filesystem replaces those headers, which clash with raylib's headers. WriteEngineFixture creates the `models` folder with std::filesystem::create_directories and sets g_modelsCreated only when it created the folder. Cleanup removes the fixture file `models/trader_synth_engine.rbm` with C std::remove; the `models` folder is removed with std::filesystem::remove(path, error_code) only when g_modelsCreated is true, the error_code overload never throwing (per the comment, a w64devkit Windows build note). src/engine/swe_scenes.cpp includes <filesystem> and Frames calls std::filesystem::create_directories with the comment "portable (MinGW mkdir takes one argument)"; it never mentions direct.h or windows.h.
