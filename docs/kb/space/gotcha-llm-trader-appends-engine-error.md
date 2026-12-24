---
id: space.gotcha-llm-trader-appends-engine-error
title: Trader_TalkBegin appends the engine error to the refusal reason on both failure exits
kind: gotcha
area: space
topics: [llm, trader, testing]
sources: ["src/space/trader.cpp:Trader_TalkBegin", "src/space/llm.cpp:Llm_LastEngineError", "#3893"]
paths: [src/space/trader.cpp, src/space/llm.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1b75574b kbs1-g2
status: draft
---
The Llm_Submit callback in Trader_TalkBegin (src/space/trader.cpp) reads Llm_LastEngineError at both failure exits. When result.status != LlmStatus::Ok it calls Trader_TalkFallback and, if Llm_LastEngineError() is non-empty, appends " (engine: " + the error + ")" to t.reply.reason before setting state Failed. When Trader_ValidateReply returns usedFallback it first fills an empty reason with "invalid reply", appends the same " (engine: " + the error + ")" suffix (again only when the error is non-empty), then sets trade { false, "trader refused", 0, 0 } and state Failed. So when Trader_ValidateReply rejects the scripted fallback text, the engine cause is visible in reply.reason even though Llm_Pump delivered LlmStatus::Ok (see space.gotcha-llm-pump-engine-fallback-drops-error).
