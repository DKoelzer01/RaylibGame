---
id: infrastructure.gotcha-llmrun-built-by-llm-tools-loop
title: "llmrun is a standalone executable built by the RAYLIBGAME_LLM_TOOLS loop; the unit-test build never compiles it"
kind: gotcha
area: infrastructure
topics: [build, tools, llm, code-worker]
sources: ["CMakeLists.txt", "tools/llm/llmrun.cpp"]
paths: [CMakeLists.txt, tools/llm/llmrun.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 976d6569 kb-infra-cards-3893j
status: draft
---
llmrun is one of two executables (with rbmconvert) built by the RAYLIBGAME_LLM_TOOLS option's foreach loop in CMakeLists.txt: each gets add_executable from tools/llm/<name>.cpp and links the engine library. tools/llm/llmrun.cpp carries its own main(), so gtest cases cannot live there — game_tests would link a duplicate main. The game_tests target is instead assembled from the unit-test-block sources the configure-time scan finds under src/engine/ and src/space/, so a unit-kind test_cmd (the $TESTS variable) never compiles tools/llm/llmrun.cpp. To check a change to llmrun.cpp, the test_cmd must build the target explicitly, e.g. `cmake --build <build-dir> --target llmrun`, then run the checks the change needs. See also infrastructure.gotcha-llmrun-links-engine-only for what the engine-only link means for the tool's code.
