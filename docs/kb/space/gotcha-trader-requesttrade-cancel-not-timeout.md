---
id: space.gotcha-trader-requesttrade-cancel-not-timeout
title: Trader_RequestTrade: a hanging backend ends via Llm_Cancel, not Timeout
kind: gotcha
area: space
topics: [llm, trader, async]
sources: ["src/space/trader.cpp:Trader_RequestTrade", "src/space/llm.cpp:Llm_Pump"]
paths: [src/space/trader.cpp, src/space/llm.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 75a02bd6 kbcards-llm-3893-b2
status: draft
---
Trader_RequestTrade (src/space/trader.cpp) submits with a 2 s deadline, pumps `while (!done && now < deadline) { Llm_Pump(); sleep 1 ms; }`, then `if (!done) Llm_Cancel(id)`, then falls back when `!done || status != LlmStatus::Ok`. The loop stops pumping at the deadline, so a backend hanging past the window usually ends via !done -> Llm_Cancel -> fallback; a delivered Timeout only happens if the entry expires between two pumps - a race. Either way: fallback text, usedFallback true, and reply.reason stays EMPTY on the transport-failure path (reason is set only on the AiJson_Parse / Ai_ValidateTradeReply failures). Trader_Converse returns {false, "trader refused", 0, 0}, no state change. Seam: space.switch-llm-test-seams.
