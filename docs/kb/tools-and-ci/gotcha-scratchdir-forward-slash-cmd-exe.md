---
id: tools-and-ci.gotcha-scratchdir-forward-slash-cmd-exe
title: "UnitTest::ScratchDir returns forward-slash paths; keep them out of Windows cmd.exe commands"
kind: gotcha
area: tools-and-ci
topics: [portability, unit-tests, windows]
sources: [tests/unit/unit_helpers.cpp, src/space/ptllm.cpp, src/space/llm.cpp, tests/scenarios/playtest_llm_fake.cpp, tests/scenarios/playtest_llm_replay_tier0.cpp, tools-and-ci.gotcha-pclose-exit-status, "#3893"]
paths: [tests/unit/unit_helpers.cpp, src/space/ptllm.cpp, src/space/llm.cpp, tests/scenarios/playtest_llm_fake.cpp, tests/scenarios/playtest_llm_replay_tier0.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 a4925c38 kb-recover-card-fix-3893
status: draft
---
UnitTest::ScratchDir() (tests/unit/unit_helpers.cpp) returns dir.generic_string(), so its paths use forward slashes on every platform, Windows included. The string suits C++ file APIs (fopen, std::filesystem) and sh; fopen-based helpers such as ScratchFile() in the same file are unaffected because the Windows file APIs accept forward slashes. The trap is shell commands: the RAYLIBGAME_PLAYTEST_LLM_CMD seam (src/space/ptllm.cpp, PtLlm_Call) passes the env var's value unchanged to _popen, and on Windows popen runs the command through cmd.exe (tools-and-ci.gotcha-pclose-exit-status), so a forward-slash absolute ScratchDir path must not go to a cmd.exe builtin. The repo's Windows-side tests instead use a relative fixture name (the DevBackendRoundTrip test in src/space/llm.cpp uses type "llm_test_fixture.json"), a native path built with std::filesystem (the Dir() helpers in tests/scenarios/playtest_llm_fake.cpp and playtest_llm_replay_tier0.cpp), or echo with inline JSON. Convert when needed: std::filesystem::path p = dir; p.make_preferred(); p.string().
