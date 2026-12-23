---
id: space.contract-synth-rbm-engine-api
title: "Synth_Gguf and Synth_Rbm are engine API, always compiled and reachable from scenario and tool code"
kind: contract
area: space
topics: [llm, tests, engine-api]
sources: ["src/engine/llm/llm_convert.h", "src/engine/llm/llm_synth.cpp:Synth_Rbm", "src/space/llm.cpp:WriteSyntheticWeights", "CMakeLists.txt", "#3104"]
paths: [src/engine/llm/llm_convert.h, src/engine/llm/llm_synth.cpp, src/space/llm.cpp, CMakeLists.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1b75574b kb-factcheck
status: draft
---
Synth_Gguf(seed) and Synth_Rbm(seed, out, err) are declared in src/engine/llm/llm_convert.h with no RAYLIBGAME_UNIT_TESTS guard and defined in src/engine/llm/llm_synth.cpp before that file's unit-test block, so they are always compiled into the engine library. The engine target publishes src/engine as a PUBLIC include directory and the scenario and tool code links it, so tests/scenarios (trader_talk_engine_synthetic.cpp) and tools/llm (llmrun.cpp, rbmconvert.cpp) call them directly. What is test-only: WriteSyntheticWeights, RemoveSyntheticWeights and WriteUnpatchedEngineBase are anonymous-namespace helpers inside the RAYLIBGAME_UNIT_TESTS block of src/space/llm.cpp - not exported; scenario code needing the context-length patch or the models/*.rbm writing duplicates that logic. Seed convention: mostly 1 for the engine and model fixtures and 7 for the llm library's adapter and trainer tests (infrastructure.test-map-synth-rbm-fixture). Exceptions: `LlmModel.ScaleKeysLoadAndFfnDerive` and `LlmModel.RopeStyleFromArch` use 7, and the file-loaded adapter fixtures in src/engine/llm/llm_forward.cpp use Synth_Rba(1, 2) to match their model's seed. The engine adapter tests in src/space/llm.cpp and the trader scenario pair Synth_Rba(1, 2) with Synth_Rbm(1).
