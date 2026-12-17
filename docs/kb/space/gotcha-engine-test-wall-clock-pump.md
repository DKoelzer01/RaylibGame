---
id: space.gotcha-engine-test-wall-clock-pump
title: Engine-backend trader tests pump on the wall clock and raise the talk deadline
kind: gotcha
area: space
topics: [llm, trader, testing]
sources: ["#1674", "#3104", "src/space/trader.cpp:Trader_TalkPump", "src/space/trader.cpp:Trader_TalkSetDeadlineForTests", "src/space/llm.cpp:Llm_Submit"]
paths: [src/space/trader.cpp, src/space/llm.cpp, tests/scenarios/trader_talk_engine_synthetic.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-17 d1cae81e lw23-kb-card-1674
status: draft
---
Llm_Submit's engine path runs LlmEngineRun on a detached std::thread; completion arrives only when a later Llm_Pump delivers it. The unit test TraderTalk.EngineFailureReasonSurfaced originally waited with a bounded busy loop (2000 iterations, a few ms), so on a loaded runner the engine thread had not finished yet: t.state stayed Waiting, and the Failed and "(engine: ...)" assertions failed intermittently (#3104). The staging fix pumps Trader_TalkPump while Trader_TalkBusy holds, under a steady_clock 20-second cap. Two related traps: Trader_TalkPump past the deadline fails the talk through Trader_TalkFallback with an empty reason (no engine suffix), so tests raise the 4.0-second production gTraderTalkDeadlineSec with Trader_TalkSetDeadlineForTests (the trader_talk_engine_synthetic scenario uses 60.0 seconds); and a wait loop that ends while the talk is still busy leaves the pending callback capturing the test's stack TraderTalk, and a later Llm_Pump delivers that dangling reference.
