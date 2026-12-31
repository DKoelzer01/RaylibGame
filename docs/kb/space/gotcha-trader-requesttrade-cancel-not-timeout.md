---
id: space.gotcha-trader-requesttrade-cancel-not-timeout
title: "Trader_RequestTrade: a hanging backend may end as a delivered Timeout or via Llm_Cancel"
kind: gotcha
area: space
topics: [llm, trader, async]
sources: ["src/space/trader.cpp:Trader_TalkBegin", "src/space/trader.cpp:Trader_TalkPump", "src/space/llm.cpp:Llm_Pump"]
paths: [src/space/trader.cpp, src/space/llm.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-28 701cb44bc coordinator-24
status: draft
---
Retired: Trader_RequestTrade, Trader_RunRequest and Trader_Converse were removed by #6506 (PR #6649), with the old trade_reply trader path. The whole subject of this card is gone; the async talk path (Trader_TalkBegin, Trader_TalkPump) now governs deadlines and cancellation. Do not use this card for new work.
