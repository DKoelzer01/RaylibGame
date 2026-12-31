---
id: space.filemap-trader-request-values
title: Where the trader LLM request's runtime values live
kind: filemap
area: space
topics: [llm, trader]
sources: [src/space/trader_talk.cpp:Trader_BuildTalkRequest, src/space/trader.cpp:Trader_TalkRequest, src/space/trader.cpp:gTraderTalkDeadlineSec, src/space/llm.cpp:LlmEngineWarmPrefix, "proposal #1667", "#3104", "#3598"]
paths: [src/space/trader_talk.cpp, src/space/trader.cpp, src/space/llm.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-28 701cb44bc coordinator-24
status: draft
---
A trader LlmRequest's values are set in Trader_BuildTalkRequest (src/space/trader_talk.cpp), called by Trader_TalkRequest (src/space/trader.cpp):

- persona: Trader_BuildTalk's system text over a TraderTalkResult; Trader_TalkRequest copies only name, place and time from Trader_PromptCtxFor (an optional Scene world feeds the [here] time/place, nullptr keeps the defaults), and trade, temper and speech are the TraderTalkResult defaults. The talk system text is the compiled constant kTraderTalkSystem (plus kTraderTalkExample without an adapter) in src/engine/llm/trader_prompt.cpp; trader_system.txt is read only by Trader_BuildSystem and Trader_SharedPrefixText.
- sharedPrefix: Trader_TalkSharedPrefix, the kTraderTalkSystem text (plus kTraderTalkExample without an adapter) and its newline, identical for every trader and every call. The engine KV prefix cache keys on it.
- messages: the conversation history (last 3 turns, when RAYLIBGAME_TRADER_HISTORY is on) as user/assistant pairs, then the current player turn, sanitized by Trader_SanitizePlayerLine, as the last user message.
- maxTokens: 44 tokens (kTraderTalkMaxTokens, user ruling 2026-12-13, #3104: short replies).
- adapterClass "trader"; prefenced true; emptyThink kTraderTalkThinkBlock.
- grammar: AiGrammar_TalkText.
- deadlineSec: set by Trader_TalkBegin from now + gTraderTalkDeadlineSec.

gTraderTalkDeadlineSec (src/space/trader.cpp, static double) is the talk deadline in seconds; its production value is 4.0 s. Trader_TalkSetDeadlineForTests overrides it in unit tests and scenarios. Trader_TalkPump, past the deadline, calls Llm_Cancel and settles the talk with "no reply in time".

Warm-up: when the engine backend is on and weights are present, the Llm_WarmUp thread (src/space/llm.cpp) loads the model and, if that succeeds, calls LlmEngineWarmPrefix(Trader_WarmPrefixText(), "trader", Trader_WarmPrefixText(true)), the shared prefix text with its newline plus the adapter variant (#3598), so the first trade call does not replay the shared prefix (no-op with RAYLIBGAME_LLM_PREFIX=0).
