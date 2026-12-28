---
id: space.switch-llm-conv-kv
title: "RAYLIBGAME_LLM_CONV_KV=1 keeps a conversation's KV between turns; off by default"
kind: switch
area: space
topics: [llm, memory, env-switches]
sources: ["src/space/llm.cpp:EngineConvKvEnabled", "src/space/llm.cpp:EngineConvFor", "src/engine/llm/llm_model.h:kLlmConvKvLimit", "#3123"]
paths: [src/space/llm.cpp, src/engine/llm/llm_model.h]
confidence: code-verified
supersedes: []
verified: 2026-12-28 701cb44bc coordinator-24
status: draft
---
Default: off. Only the exact value 1 turns it on; it stays off until the real memory with the full conversation count has been measured. On, LlmEngineRun keeps one ConvKv per LlmRequest.conversationId (0 = none) and feeds only the tokens not already held. kLlmConvKvLimit is the one place for the limits: own positions per conversation (200) and conversations kept (2, least recently used goes first; set 1 for a small PC). A prompt that does not fit, or a failed allocation, runs one-shot on the whole prompt; history is never cut. A model load drops all kept KV. The trader panel sends history only when `RAYLIBGAME_TRADER_HISTORY` is on (default off); with it off the panel clears the history before each send.
