---
id: space.subsystem-playtester-llm-usage
title: "Playtester LLM call: PtLlm_Call transport and where token usage flows"
kind: subsystem
area: space
topics: [playtester, llm]
sources: ["src/space/ptllm.cpp:PtLlm_Call", "src/space/ptpolicyllm.cpp:PtPolicy_Llm::Call", "src/space/ptjson.cpp:PtJson_Usage", "src/space/ptrun.cpp", "src/space/ptreport.cpp", "#3101", "#3201"]
paths: [src/space/ptllm.cpp, src/space/ptpolicyllm.cpp, src/space/ptjson.cpp, src/space/ptrun.cpp, src/space/ptreport.cpp, src/space/ptobserve.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
`PtLlm_Call(url, bodyFile, timeoutS)` (src/space/ptllm.cpp) returns `PtLlmReply {ok, body, error, ms}` by running one curl command through _popen
(curl.exe on Windows): POST the body file as JSON. Test seam: the env var `RAYLIBGAME_PLAYTEST_LLM_CMD` replaces the whole command, so tests never touch the
network. Pinned errors: "curl exit <code>", "empty reply", "could not run curl". An empty body is an error.

Token usage: `PtPolicy_Llm::Call` (src/space/ptpolicyllm.cpp) keeps the raw reply and `PtJson_Usage(body, prompt, completion)` (ptjson.cpp) parses its usage
object; the policy accumulates them (reset to 0 when a call fails so a turn does not repeat the last usage) and exposes `LastPromptTokens()`. `PtRun_Step`
(ptrun.cpp) copies them into the `PtTurnLog`; `ptreport.cpp` sums and prints them in the jsonl and report. A new per-reply metric needs all three points.
Not on staging: an authenticated PtLlm_CallAuth (key file sent via a header file); do not assume it exists.

`PtObs_Collect` (src/space/ptobserve.cpp) leaves `newRecipes` and `events` as passed in, and the run loop fills neither, so
`PtObs_Text` shows no recipe-discovery or event lines unless the caller seeds them. They are caller-owned until a change
claims them.
