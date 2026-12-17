---
id: space.gotcha-trader-requesttrade-cancel-not-timeout
title: "Trader_RequestTrade: a hanging backend ends via Llm_Cancel, not Timeout"
kind: gotcha
area: space
topics: [llm, trader, async]
sources: ["src/space/trader.cpp:Trader_RequestTrade", "src/space/llm.cpp:Llm_Pump", "src/space/trader.cpp:Trader_BuildRequest", "src/space/trader.cpp:Trader_RunRequest"]
paths: [src/space/trader.cpp, src/space/llm.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 81c9f940 kb-space-cards-3893zzc
status: draft
---
Trader_RequestTrade (src/space/trader.cpp) builds its request with Trader_BuildRequest, which sets request.deadlineSec = now + gTraderTalkDeadlineSec (initialized to 4.0 in src/space/trader.cpp). Trader_TalkSetDeadlineForTests overrides it, and both Trader_TalkBegin (the async talk path) and Trader_BuildRequest read it, so the override covers the request deadline on both paths. Trader_RunRequest (the synchronous Trader_RequestTrade / Trader_Converse path) then pumps `while (!done && now < deadline) { Llm_Pump(); sleep 1 ms; }` with its own hard-coded wall deadline, the literal `std::chrono::duration<double>(4.0)` in Trader_RunRequest, which gTraderTalkDeadlineSec does not govern: raising the override past that literal extends request.deadlineSec but not this loop, so a synchronous call still ends via !done at the literal. Then `if (!done) Llm_Cancel(id)`, then falls back when `!done || status != LlmStatus::Ok`. The loop stops pumping at the wall deadline, so a backend hanging past the window usually ends via !done -> Llm_Cancel -> fallback; a delivered Timeout only happens if the entry expires between two pumps - a race. Either way: fallback text, usedFallback true, and reply.reason stays EMPTY on the transport-failure path (reason is set only on the AiJson_Parse / Ai_ValidateTradeReply failures in Trader_ValidateReply). Trader_Converse returns {false, "trader refused", 0, 0}, no state change. Seam: space.switch-llm-test-seams.
