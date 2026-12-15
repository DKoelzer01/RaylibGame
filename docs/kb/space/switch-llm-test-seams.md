---
id: space.switch-llm-test-seams
title: "LLM test seams: scripted file (one line per call) and dev backend + PLAYTEST_LLM_CMD"
kind: switch
area: space
topics: [llm, testing, env-switches]
sources: ["src/space/llm.cpp:ScriptedReply", "src/space/ptllm.cpp:PtLlm_Call", "src/space/ptjson.cpp:PtJson_Content", "src/space/llm.cpp:UnsetScriptedFile"]
paths: [src/space/llm.cpp, src/space/ptllm.cpp, src/space/ptjson.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 81c9f940 kb-space-cards-3893zzc
status: draft
---
Two env-only seams for Llm_Submit callers (src/space/llm.cpp). (1) RAYLIBGAME_LLM_SCRIPTED_FILE: ScriptedReply serves ONE LINE per call - the file's non-empty lines, lines[(n-1) % lines.size()] with n the call counter, delivered Ok on the next Llm_Pump; a multi-line reply (the trade text of core.contract-trader-reply-text) can never come through it. (2) RAYLIBGAME_LLM_DEV_BACKEND set non-empty: Llm_Submit writes llm_body_<id>.json to the cwd and a detached thread runs PtLlm_Call (src/space/ptllm.cpp), which executes RAYLIBGAME_PLAYTEST_LLM_CMD instead of curl: stdout is the JSON body, PtJson_Content (src/space/ptjson.cpp) scans it for the "content" key and unescapes \n \r \t \" \\ \/ \b \f \u; non-zero exit or empty body -> LlmStatus::Failed; still running past deadlineSec -> LlmStatus::Timeout, entry cancelled and dropped on later pumps without a callback. This scripted-reply Ok fallback applies to the engine backend only: it happens when RAYLIBGAME_LLM_ENGINE_BACKEND is set with weights present and the engine call fails (space.gotcha-llm-pump-engine-fallback-drops-error). A RAYLIBGAME_LLM_DEV_BACKEND failure delivers LlmStatus::Failed, not a scripted reply; Llm_Submit takes the dev-backend branch first, so the two backends are mutually exclusive. Usage: space.subsystem-playtester-llm-usage.

ScriptedReply reads the variable as `const char* file = getenv("RAYLIBGAME_LLM_SCRIPTED_FILE"); if (file && *file)`: an empty value counts as unset and falls through to the default "scripted reply N" line, exactly like a missing variable. The unit-test helper UnsetScriptedFile (src/space/llm.cpp RAYLIBGAME_UNIT_TESTS block) uses `_putenv("RAYLIBGAME_LLM_SCRIPTED_FILE=")` under _WIN32 and `unsetenv` otherwise, so an empty value is a valid unset on Windows.
