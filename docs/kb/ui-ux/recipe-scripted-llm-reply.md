---
id: ui-ux.recipe-scripted-llm-reply
title: "Driving the trader/LLM seam in tests: scripted file backend vs dev-backend command override"
kind: recipe
area: ui-ux
topics: [llm, trader, testing]
sources: ["src/space/llm.cpp:ScriptedReply", "src/space/llm.cpp:Llm_Submit", "src/space/trader.cpp:Trader_LlmEnabled", "src/space/ptllm.cpp:PtLlm_Call", "src/space/ptjson.cpp:PtJson_Content", "tests/scenarios/llm_api_fake.cpp", "#3893"]
paths: [src/space/llm.cpp, src/space/trader.cpp, src/space/ptllm.cpp, src/space/ptjson.cpp, tests/scenarios/llm_api_fake.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 976d6569 kb-uiux-cards-3893i
status: draft
---

Two env seams drive the async Llm API (src/space/llm.cpp) and the trader seam
(src/space/trader.cpp) from a test or scenario with no model.

**Scripted.** Set RAYLIBGAME_LLM_SCRIPTED_FILE to a file of reply lines:
ScriptedReply returns one non-empty file line per Llm_Submit call (cycling; with
no file it returns "scripted reply N"), delivered as LlmStatus::Ok on the first
Llm_Pump. The trader path also needs RAYLIBGAME_TRADER_LLM=1, or `llm 1` in settings.txt when the env var is unset/empty (Trader_LlmEnabled; the env var overrides both ways).
A scripted reply is one file line, while Ai_ParseTradeText takes a reply of three
lines plus a final newline, so the trader seam ends usedFallback and
Trader_TalkBegin lands Failed.

**Dev backend.** Set RAYLIBGAME_LLM_DEV_BACKEND to any URL plus
RAYLIBGAME_PLAYTEST_LLM_CMD to a shell command whose stdout is the reply body:
the command replaces curl in PtLlm_Call (src/space/ptllm.cpp), so the URL is
not used. The body must be JSON with a "content" string (PtJson_Content
scans it and unescapes); a failing command or empty body gives LlmStatus::Failed.
SetDevBackend and ClearDevBackend in trader.cpp set and clear RAYLIBGAME_TRADER_LLM,
RAYLIBGAME_LLM_DEV_BACKEND and RAYLIBGAME_PLAYTEST_LLM_CMD.

**Partials.** The engine thread's sink writes the partial text, and Llm_Pump
calls onPartial with it on the engine backend.

**Scenario pattern.** tests/scenarios/llm_api_fake.cpp: PtLlm_WriteFile writes
the fixture body, both env vars are set (cat on POSIX, type on Windows), then
Llm_Submit and Llm_Pump run inside a realTime step with c.waitingForWall.
