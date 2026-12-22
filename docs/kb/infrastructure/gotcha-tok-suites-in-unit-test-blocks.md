---
id: infrastructure.gotcha-tok-suites-in-unit-test-blocks
title: "The LLM tokenizer unit-test suites live in the RAYLIBGAME_UNIT_TESTS blocks of the llm sources"
kind: gotcha
area: infrastructure
topics: [llm, tests, tokenizer]
sources: ["src/engine/llm/llm_tokenizer.cpp", "src/engine/llm/llm_bpe.cpp", "src/engine/llm/llm_pretok.cpp", "src/engine/llm/llm_chat.cpp", "CMakeLists.txt"]
paths: [src/engine/llm/llm_tokenizer.cpp, src/engine/llm/llm_bpe.cpp, src/engine/llm/llm_pretok.cpp, src/engine/llm/llm_chat.cpp, CMakeLists.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-15 976d6569 kb-infra-cards-3893j
status: draft
---
The tokenizer's unit tests live inside the implementation files: the suites TokHelpers, TokLoad and TokGolden sit in the RAYLIBGAME_UNIT_TESTS block of src/engine/llm/llm_tokenizer.cpp, TokBpe in llm_bpe.cpp and TokPre in llm_pretok.cpp (TokChat in llm_chat.cpp). The game_tests target in CMakeLists.txt scans src/engine/*.cpp and src/space/*.cpp at configure time for a line starting `#ifdef RAYLIBGAME_UNIT_TESTS`, then compiles each hit again with that define set by target_compile_definitions. So a tokenizer edit is compile-checked and tested by the unit binary: `$TESTS --gtest_filter='Tok*'` runs the suites. The shared fixture Tok_FixtureParts (llm_tokenizer.cpp) builds a synthetic 512-token vocabulary that the BPE and chat suites encode against.
