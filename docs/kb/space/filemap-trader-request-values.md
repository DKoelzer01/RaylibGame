---
id: space.filemap-trader-request-values
title: Where the trader LLM request's runtime values live
kind: filemap
area: space
topics: [llm, trader]
sources: [src/space/trader.cpp:Trader_BuildRequest, src/space/trader.cpp:gTraderTalkDeadlineSec, src/space/llm.cpp:LlmEngineWarmPrefix, "proposal #1667", "#3104", "#3598"]
paths: [src/space/trader.cpp, src/space/llm.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1b75574b kb-factcheck
status: draft
---
A trader LlmRequest's values are set in Trader_BuildRequest (src/space/trader.cpp):

- persona: Trader_BuildSystem over the prompt ctx; an optional Scene world feeds the [here] time/place, nullptr keeps the defaults.
- sharedPrefix: the persona text before the first "[you]\n" section marker - the fixed trader_system.txt text and its newline (Trader_WarmPrefixText), identical for every trader and every call. Empty when the marker is missing, and llm.cpp then falls back to the whole-persona split. The engine KV prefix cache keys on it.
- messages: the conversation history as user/assistant turns, then the current player turn - sanitized by Trader_SanitizePlayerLine and wrapped by Trader_BuildTurn - as the last user message.
- maxTokens: 44 tokens (user ruling 2026-12-13, #3104: short replies).
- adapterClass "trader"; prefenced true.
- grammar: AiGrammar_TradeText over the Trader_BuildCtxJson stock-band JSON. A failed ctx or grammar build leaves it empty; the engine backend rejects grammar-less requests, so the scripted fallback answers.
- deadlineSec: an absolute steady_clock-seconds mark, now + gTraderTalkDeadlineSec.

gTraderTalkDeadlineSec (src/space/trader.cpp, static double) is the talk deadline in seconds; its production value is 4.0 s. Trader_TalkSetDeadlineForTests overrides it in unit tests and scenarios. The blocking path (Trader_RunRequest, behind Trader_RequestTrade and Trader_Converse) also stops waiting after a hard-coded 4.0 s.

Trader_TalkBegin re-derives the same deadline and wires request.onPartial streaming (state Waiting -> Streaming, partial text). Trader_TalkPump, past the deadline, calls Llm_Cancel and Trader_TalkFallback; state Failed.

Warm-up: when the engine backend is on and weights are present, the Llm_WarmUp thread (src/space/llm.cpp) loads the model and, if that succeeds, calls LlmEngineWarmPrefix(Trader_WarmPrefixText(), "trader"), the shared prefix text with its newline, (#3598) so the first trade call does not replay the shared prefix (no-op with RAYLIBGAME_LLM_PREFIX=0).
